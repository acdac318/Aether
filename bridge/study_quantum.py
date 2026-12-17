"""Local Study access to the two CPU simulators in the Aether JSON CLI."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess


HERE = Path(__file__).resolve().parent
FILES = ('bridge/aether.cjs', 'src/model.js', 'src/chem.js', 'src/quantum.js',
         'src/cluster.js', 'src/qe.js', 'src/tuning.js', 'src/sqd.js',
         'src/molecular-symmetry.js')
MOLECULE = {'name', 'sample', 'xyz', 'atoms', 'charge'}
FIELDS = {
    'vqe': MOLECULE | {'distance', 'shots', 'steps', 'seed', 'counts'},
    'sqd': MOLECULE | {'basisSet', 'multiplicity', 'occupied', 'virtual', 'shots',
                       'repeats', 'seed', 'maxDeterminants', 'amplitudeScale'},
}


def _node():
    name = 'node.exe' if os.name == 'nt' else 'node'
    bundled = HERE.parent / 'runtime' / 'node' / name
    if bundled.is_file():
        return bundled
    # Skip relative PATH entries and launcher scripts, including .cmd and .bat.
    for folder in os.get_exec_path():
        path = Path(folder) / name
        if path.is_absolute() and path.is_file() and os.access(path, os.X_OK):
            return path.resolve()
    return None


def _run(argv, payload, seconds):
    # No inherited preload hooks, user configuration, credentials or NODE_OPTIONS.
    env = {k: os.environ[k] for k in ('SystemRoot', 'WINDIR', 'TEMP', 'TMP') if k in os.environ}
    return subprocess.run(argv, input=payload, capture_output=True, timeout=seconds,
                          env=env, cwd=HERE.parent, shell=False,
                          creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))


def _probe():
    out = dict(available=False, operations=[], missing=[], node=None, code=None)
    if HERE.name != 'bridge':
        out['missing'] = ['Aether Kit or Desktop bridge and src folders (absent from Python wheel)']
        return out, None
    h = hashlib.sha256()
    for name in FILES:
        path = HERE.parent / name
        if not path.is_file() or path.resolve() != path:
            out['missing'].append(name)
            continue
        h.update(name.encode() + b'\0' + hashlib.sha256(path.read_bytes()).digest())
    if out['missing']:
        return out, None
    out['code'] = h.hexdigest()
    node = _node()
    if node:
        v = _run([node, '--version'], b'', 5)
        version = v.stdout.decode('ascii', 'replace').strip()
        match = re.fullmatch(r'v(\d+)\.\d+\.\d+', version)
        if not v.returncode and match and int(match[1]) >= 18:
            out.update(available=True, operations=list(FIELDS), node=version)
            return out, node
    out['missing'] = ['Node.js 18+ in runtime/node or PATH']
    return out, None


def capabilities():
    """Version and code identity for Study cache invalidation, without local paths."""
    try:
        return _probe()[0]
    except (OSError, subprocess.SubprocessError) as exc:
        return dict(available=False, operations=[], missing=[type(exc).__name__], node=None, code=None)


def _energy(n):
    if type(n) not in (int, float) or not math.isfinite(n):
        raise ValueError('Missing or non-finite simulator energy')
    return n


def calculate(job):
    if type(job) is not dict or type(job.get('kind')) is not str or job['kind'] not in FIELDS:
        raise ValueError('Choose vqe or sqd')
    kind = job['kind']
    args = job.copy()
    del args['kind']
    timeout = args.pop('maxSeconds', 60)
    if type(timeout) is not int or timeout < 1:
        raise ValueError('maxSeconds must be a positive integer')
    if args.keys() - FIELDS[kind]:
        raise ValueError('Unsupported local simulator field')
    if len(args.keys() & {'sample', 'atoms', 'xyz', 'distance'}) != 1:
        raise ValueError('Supply one geometry or an H2 VQE distance in angstroms')
    # The CLI validates the complete nested input against its closed schema.
    payload = json.dumps(args, ensure_ascii=False, allow_nan=False, separators=(',', ':')).encode()
    if len(payload) > 2 * 1024 * 1024:
        raise ValueError('Simulator input exceeds the CLI limit of 2 MiB')
    runtime, node = _probe()
    if node is None:
        raise ValueError('Local quantum simulator unavailable. Missing ' + ', '.join(runtime['missing']))
    proc = _run([node, HERE / 'aether.cjs', kind], payload, timeout)
    if proc.returncode:
        try:
            error = json.loads(proc.stderr)['error']
        except (ValueError, KeyError, TypeError):
            error = f'Node simulator exited with status {proc.returncode}'
        raise ValueError(str(error)[:1000])
    raw = json.loads(proc.stdout)
    if raw.get('simulation') is not True or raw.get('energyUnit') != 'Ha':
        raise ValueError('Unexpected simulator result')
    exact = _energy(raw.get('exactEnergy'))
    energy = _energy(raw.get('energy'))
    out = dict(kind=kind, simulation=True, backend='Aether local CPU', runtime=runtime,
               energyUnit='Ha', exactEnergyHa=exact, hfEnergyHa=_energy(raw.get('hfEnergy')),
               simulationResult=raw)
    if kind == 'vqe':
        out.update(idealEnergyHa=energy, estimator='ideal H2 VQE, STO-3G')
        if 'shots' in args:
            sample = raw['sampled']
            energy = _energy(sample['energy'])
            out.update(estimator='finite-shot H2 VQE, STO-3G',
                       standardErrorHa=_energy(sample['standardError']),
                       idealAtThetaHa=_energy(sample['idealAtTheta']))
        if 'counts' in args:
            out['measuredEnergyHa'] = _energy(raw['measured']['energy'])
    else:
        if raw.get('format') != 'aether.sqd.v1' or energy < exact - 1e-8:
            raise ValueError('Invalid active-space SQD result')
        out.update(estimator='lowest selected-subspace energy across repeats',
                   meanEnergyHa=_energy(raw['meanEnergy']), standardDeviationHa=raw['standardDeviation'])
    # A finite-shot estimator may fluctuate below the exact energy. Keep the
    # analytic expectation and exact active-space reference distinct from it.
    return dict(out, energyHa=energy, energy=energy)
