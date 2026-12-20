"""Linux-only, single-host ORCA/Open MPI affinity. Trusted local inputs only."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time

_HERE = str(Path(__file__).resolve())
_MAX = 256


def _check(ok, message):
    if not ok:
        raise RuntimeError(message)


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _write(path, data):
    with path.open('xb') as stream:
        stream.write(data)


def _record(path, obj):
    _write(path, (json.dumps(obj, ensure_ascii=True, sort_keys=True) + '\n').encode('ascii'))


def _read(path):
    return json.loads(path.read_bytes())


def ordered_cpus(cpus=None):
    """Use one allowed thread of each core before taking further SMT siblings."""
    _check(sys.platform.startswith('linux') and hasattr(os, 'sched_getaffinity'), 'Linux CPU affinity required')
    allowed = os.sched_getaffinity(0)
    selected = list(allowed if cpus is None else cpus)
    _check(all(type(x) is int and x in allowed for x in selected) and len(set(selected)) == len(selected),
           'Invalid or duplicate logical CPU in allocation')
    selected.sort()
    groups = {}
    for cpu in selected:
        topology = Path('/sys/devices/system/cpu/cpu%d/topology' % cpu)
        try:
            key = (topology / 'thread_siblings_list').read_text(encoding='ascii').strip()
        except (OSError, UnicodeError):
            return selected
        if not key or not re.fullmatch(r'[0-9,-]+', key):
            return selected
        groups.setdefault(key, []).append(cpu)
    width = max((len(g) for g in groups.values()), default=0)
    return [g[i] for i in range(width) for g in groups.values() if len(g) > i]


def _cpu_ids(cpus):
    _check(sys.platform.startswith('linux') and hasattr(os, 'sched_getaffinity'), 'Linux CPU affinity required')
    _check(isinstance(cpus, (tuple, list)) and 1 <= len(cpus) <= _MAX, 'Expected 1 to 256 logical CPUs')
    _check(all(type(x) is int and x >= 0 for x in cpus) and len(set(cpus)) == len(cpus), 'Repeated or invalid CPU')
    _check(set(cpus) <= os.sched_getaffinity(0), 'CPU outside the current allocation')
    return list(cpus)


def _bind(cpus):
    _cpu_ids(cpus)
    os.sched_setaffinity(0, set(cpus))
    actual = sorted(os.sched_getaffinity(0))
    _check(actual == sorted(cpus), 'Kernel did not retain requested affinity')
    return actual


def prepare_input(text, ranks, expected_sha256=None):
    """Replace one decimal NProcs token. All other source bytes are preserved."""
    _check(type(text) is str and text and '\x00' not in text, 'Expected trusted UTF-8 ORCA input')
    source = text.encode('utf-8')
    _check(len(source) <= 16 * 1024 * 1024, 'Input exceeds 16 MiB')
    source_hash = _digest(source)
    if expected_sha256 is not None:
        _check(isinstance(expected_sha256, str) and source_hash == expected_sha256.lower(),
               'Source input SHA-256 mismatch')
    _check(type(ranks) is int and 1 <= ranks <= _MAX, 'Invalid rank count')
    # Keep offsets into original input unchanged, including CRLF and comments.
    clean = re.sub(r'#[^\r\n]*', lambda m: ' ' * len(m[0]), text)
    _check(not re.search(r'(?i)\bpal\d+\b|\$new_job\b|\bnprocs_[A-Za-z0-9_]+\b', clean),
           'Ambiguous PAL shortcut, grouped parallelism, or multiple jobs')
    _check(len(re.findall(r'(?i)%pal\b', clean)) == 1 and len(re.findall(r'(?i)\bnprocs\b', clean)) == 1,
           'Require exactly one %pal nprocs N end block')
    match = re.search(r'(?im)^[ \t]*%pal\s+nprocs\s+([1-9][0-9]{0,5})\s+end[ \t]*\r?$', clean)
    _check(match, 'Require a simple standalone %pal nprocs N end block')
    start, end = match.span(1)
    patched = text[:start] + str(ranks) + text[end:]
    restored = patched[:start] + text[start:end] + patched[start+len(str(ranks)):]
    _check(_digest(restored.encode('utf-8')) == source_hash, 'Unexpected ORCA input change')
    return patched


def _executable(path):
    p = Path(path)
    _check(p.is_absolute() and p.is_file() and os.access(p, os.X_OK),
           'An absolute executable path is required')
    return str(p.absolute())


def _launcher():
    path = shutil.which('mpirun')
    _check(path, 'mpirun missing from trusted PATH')
    path = _executable(path)
    info = str(Path(path).with_name('ompi_info'))
    for cmd in ([path, '--version'], [info, '--version']):
        try:
            proc = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=10, check=False)
        except (OSError, subprocess.TimeoutExpired):
            continue
        m = re.search(rb'(?i)(?:Open MPI\)?|OpenRTE\)?)\s+v?([45]\.\d+(?:\.\d+)?)', proc.stdout)
        if m and proc.returncode == 0:
            return path, m.group(1).decode('ascii')
    raise RuntimeError('Open MPI 4.x or 5.x required')


def _launch_args(argv, count, orca):
    """Accept a single local ORCA MPI module and no launcher overrides."""
    width = None
    i = 0
    while i < len(argv):
        if argv[i] in ('-np', '--np', '-n', '--n') and i + 1 < len(argv):
            _check(width is None and argv[i+1] == str(count), 'Wrong number of MPI ranks')
            width = count
            i += 2
        elif argv[i:i+2] == ['--bind-to', 'none']:
            i += 2
        elif argv[i] == '--oversubscribe':
            i += 1
        else:
            break
    _check(width and i < len(argv) and ':' not in argv[i:], 'Unexpected MPI launcher syntax')
    driver = Path(orca).resolve()
    module = Path(argv[i])
    _check(re.fullmatch(r'orca_[A-Za-z0-9_]+_mpi', module.name), 'Unexpected ORCA MPI module')
    if not module.is_absolute():
        _check(module.name == argv[i], 'Relative MPI module path is not supported')
        module = driver.parent / module
    _check(module.resolve().parent == driver.parent, 'MPI executable outside ORCA directory')
    return [_executable(module), *argv[i+1:]]


def _rank_rows(folder, cpus):
    rows = [_read(folder / ('rank-%d.json' % i)) for i in range(len(cpus))]
    _check(len(list(folder.glob('rank-*.json'))) == len(cpus), 'Unexpected MPI rank files')
    _check(sorted(r['rank'] for r in rows) == list(range(len(cpus))), 'Missing or duplicate global rank')
    for i, row in enumerate(rows):
        _check(row['local_rank'] == i and row['affinity'] == [cpus[i]] and
               row['size'] == len(cpus) and row['host'] == socket.gethostname(),
               'Rank affinity audit failed')
    return rows


def _rank(argv):
    folder = Path(argv[0])
    cpus = json.loads(os.environ['AETHER_PIN_CPUS'])
    count = len(cpus)
    env = os.environ
    rank, local, size, local_size = [int(env['OMPI_COMM_WORLD_' + key])
                                    for key in ('RANK', 'LOCAL_RANK', 'SIZE', 'LOCAL_SIZE')]
    _check(len(set(cpus)) == count == size == local_size and 0 <= local < count and
           0 <= rank < count and socket.gethostname() == env['AETHER_PIN_HOST'],
           'Open MPI world is not the expected local allocation')
    actual = _bind([cpus[local]])
    data = dict(rank=rank, local_rank=local, size=size, affinity=actual,
                pid=os.getpid(), host=socket.gethostname())
    row = folder / ('rank-%d.json' % local)
    _record(row, data)
    # The ready marker is created only after the complete record has been closed.
    _write(folder / ('ready-%d' % local), b'')
    deadline = time.monotonic() + 60
    verified = folder / 'all-pinned'
    while not verified.exists():
        if local == 0 and all((folder / ('ready-%d' % i)).exists() for i in range(count)):
            _rank_rows(folder, cpus)
            _write(verified, b'')
            break
        _check(time.monotonic() < deadline, 'Timed out verifying all MPI ranks')
        time.sleep(.025)
    _check(os.sched_getaffinity(0) == {cpus[local]}, 'Affinity changed before module launch')
    os.execv(argv[1], argv[1:])


def _launch(argv):
    env = os.environ
    cpus = _cpu_ids(json.loads(env['AETHER_PIN_CPUS']))
    _bind(cpus)
    root = Path(env['AETHER_PIN_ROOT'])
    folder = Path(tempfile.mkdtemp(prefix='module-', dir=root))
    module = _launch_args(argv, len(cpus), env['AETHER_PIN_DRIVER'])
    _record(folder / 'module.json', dict(name=Path(module[0]).name, ranks=len(cpus)))
    # No hostfile, Slurm fan-out or additional launcher options are accepted.
    command = [env['AETHER_PIN_REAL'], '--host', 'localhost:%d' % len(cpus),
               '--bind-to', 'none', '-np', str(len(cpus)),
               sys.executable, '-I', '-B', _HERE, '_rank', str(folder), *module]
    code = subprocess.run(command, check=False).returncode
    _check(code == 0, 'MPI module returned %d' % code)
    _rank_rows(folder, cpus)
    _check((folder / 'all-pinned').is_file(), 'Missing MPI affinity barrier')
    _write(folder / 'complete', b'')


def _driver():
    env = os.environ
    cpus = json.loads(env['AETHER_PIN_CPUS'])
    _record(Path(env['AETHER_PIN_ROOT']) / 'driver.json', dict(affinity=_bind(cpus)))
    executable = env['AETHER_PIN_DRIVER']
    os.execv(executable, [executable, 'job.inp'])


def run_orca(executable, text, directory, cpus, *, expected_sha256=None):
    """Run one trusted local input. Keep the parent mask unchanged.
    The caller must ensure the origin/hash, sidecars, resources, and job success.
    """
    driver = _executable(executable)
    cpus = _cpu_ids(cpus)
    ranks = len(cpus)
    content = prepare_input(text, ranks, expected_sha256).encode('utf-8')
    work = Path(directory).resolve(strict=True)
    _check(work.is_dir(), 'Job directory is not a directory')
    root = work / '.aether-affinity'
    inp, out = work / 'job.inp', work / 'job.out'
    report = work / 'job.placement.json'
    _check(not any(os.path.lexists(p) for p in (root, inp, out, report, work/'job.gbw', work/'job.nodes')),
           'Use a fresh job directory without job.inp/.out/.gbw/.nodes or a previous placement')
    mpi, version = _launcher() if ranks > 1 else ('', '')
    data = dict(cpus=cpus, ranks=ranks, source_sha256=_digest(text.encode('utf-8')),
                input_sha256=_digest(content), hash=_digest(content), audit=[], openmpi=version,
                returncode=None, verified=False)
    root.mkdir(mode=0o700)
    try:
        for binary in ('mpirun', 'mpiexec'):
            shim = root / binary
            _write(shim, b'#!/bin/sh\nexec "$AETHER_PIN_PYTHON" -I -B "$AETHER_PIN_SOURCE" _launch "$@"\n')
            shim.chmod(0o700)
        env = os.environ.copy()
        _check('OMPI_COMM_WORLD_RANK' not in env, 'Run from a local worker, not inside another MPI rank')
        for name in list(env):
            if name.startswith(('OMPI_MCA_', 'PRTE_MCA_', 'AETHER_PIN_')):
                env.pop(name)
        env.update(AETHER_PIN_CPUS=json.dumps(cpus, separators=(',', ':')),
                   AETHER_PIN_HOST=socket.gethostname(), AETHER_PIN_DRIVER=driver,
                   AETHER_PIN_ROOT=str(root), AETHER_PIN_REAL=mpi,
                   AETHER_PIN_PYTHON=sys.executable, AETHER_PIN_SOURCE=_HERE,
                   PATH=os.pathsep.join([str(root), os.environ.get('PATH', os.defpath)]),
                   OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                   BLIS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1', NUMEXPR_NUM_THREADS='1',
                   OMP_PROC_BIND='false', OMP_DYNAMIC='false')
        if version.startswith('4.'):
            env.update(OMPI_MCA_plm='isolated', OMPI_MCA_ras='^slurm')
        elif version.startswith('5.'):
            env.update(PRTE_MCA_plm='^slurm', PRTE_MCA_ras='^slurm')
        _write(inp, content)
        _check(_digest(inp.read_bytes()) == data['hash'], 'Input changed before execution')
        with out.open('xb') as log:
            code = subprocess.run([sys.executable, '-I', '-B', _HERE, '_driver'],
                                  cwd=work, env=env, stdin=subprocess.DEVNULL, stdout=log,
                                  stderr=subprocess.STDOUT, check=False).returncode
        data['returncode'] = code
        _check(inp.is_file() and not inp.is_symlink() and _digest(inp.read_bytes()) == data['hash'],
               'Input changed during execution')
        _check(_read(root / 'driver.json')['affinity'] == sorted(cpus), 'ORCA driver mask mismatch')
        for folder in sorted(root.glob('module-*')):
            _check((folder / 'complete').is_file(), 'Incomplete Open MPI module audit')
            module = _read(folder / 'module.json')
            module['workers'] = _rank_rows(folder, cpus)
            data['audit'].append(module)
        _check((ranks == 1 and not data['audit']) or (ranks > 1 and data['audit']),
               'Unexpected MPI usage or no intercepted Open MPI modules')
        data['verified'] = True
        _check(code == 0, 'ORCA driver returned %d' % code)
        return data
    except Exception as exc:
        data['error'] = str(exc)
        raise
    finally:
        _record(report, data)


def _cli():
    parser = argparse.ArgumentParser(description='Pin one trusted local ORCA calculation on Linux')
    parser.add_argument('--orca', required=True, help='absolute local ORCA executable')
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--sha256', required=True, help='independently verified source SHA-256')
    parser.add_argument('--directory', type=Path, required=True, help='fresh directory with trusted sidecars')
    parser.add_argument('--cpus', required=True, help='ordered logical CPU IDs, for example 0,4,8,12')
    parser.add_argument('--confirm', action='store_true', help='I trust the program, input and sidecars')
    args = parser.parse_args()
    if not args.confirm:
        parser.error('Review and trust all local files, then supply --confirm')
    if not re.fullmatch(r'[0-9]+(?:,[0-9]+)*', args.cpus):
        parser.error('Expected comma-separated CPU IDs')
    data = run_orca(args.orca, args.input.read_bytes().decode('utf-8'), args.directory,
                    list(map(int, args.cpus.split(','))), expected_sha256=args.sha256)
    print(json.dumps(data))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] in ('_driver', '_rank', '_launch'):
        _check(os.environ.get('AETHER_PIN_SOURCE') == _HERE, 'Missing placement context')
        if sys.argv[1] == '_driver':
            _driver()
        elif sys.argv[1] == '_rank':
            _rank(sys.argv[2:])
        else:
            _launch(sys.argv[2:])
    else:
        _cli()
