"""Compare complete periodic NEO runs from two checkouts, one fresh process per run.

Run from source with AETHER_RADIAL_LIBRARY and AETHER_RUST_LIBRARY set.
The old checkout must have tests/rust_periodic.py and the same JSON input.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

STATES = ('clamped', 'H', 'D')


def signature(row):
    result = row['result']
    if not result['converged']:
        raise ValueError('SCF did not converge')
    raw = json.dumps([result[s] for s in STATES], allow_nan=False, sort_keys=True).encode()
    value = hashlib.sha256(raw).hexdigest()
    if value != row['summary']['statesSHA256']:
        raise ValueError('Incomplete or modified result')
    return value


def run(root, case, directory, label, env):
    filename = directory / (label + '.json')
    clock = time.perf_counter()
    with (directory / (label + '.log')).open('xb') as log:
        proc = subprocess.Popen([sys.executable, '-IB', str(root/'tests/rust_periodic.py'),
                                 case, str(filename)], env=env, stderr=log)
        if hasattr(os, 'wait4'):
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            peak = usage.ru_maxrss / (1024**2 if sys.platform == 'darwin' else 1024)
        else:
            proc.wait()
            peak = None  # The OS high-water mark is only reported where available.
    seconds = time.perf_counter() - clock
    if proc.returncode:
        raise RuntimeError(f'{label} failed, see {label}.log')
    data = json.loads(filename.read_bytes())
    signature(data)
    summary = dict(data['summary'], endToEnd=seconds, peakRSSMiB=peak, label=label)
    # Compression and validation are outside the timed interval.
    packed = gzip.compress(json.dumps(data, separators=(',', ':'), allow_nan=False).encode(),
                           compresslevel=6, mtime=0)
    archive = filename.with_suffix('.json.gz')
    archive.write_bytes(packed)
    if json.loads(gzip.decompress(archive.read_bytes())) != data:
        raise ValueError('Failed lossless round trip')
    filename.unlink()
    return data, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['ice', 'lih'])
    parser.add_argument('old_source', type=Path)
    parser.add_argument('new_output_directory', type=Path)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--repeat', type=int, default=1)
    args = parser.parse_args()
    if args.repeat < 1 or args.workers < 1:
        parser.error('Use positive --repeat and --workers')
    new = Path(__file__).resolve().parents[1]
    old = args.old_source.resolve()
    job = Path('tests') / ('rust-' + args.case + '.json')
    if json.loads((new/job).read_bytes()) != json.loads((old/job).read_bytes()):
        parser.error('Inputs differ between checkouts')
    env = os.environ.copy()
    for key in ('AETHER_RADIAL_LIBRARY','AETHER_RUST_LIBRARY'):
        if not Path(env.get(key, '')).is_file():
            parser.error('Set ' + key)
        env[key] = str(Path(env[key]).resolve())
    env.update(AETHER_NEO_TRACE='1', AETHER_RUST_THREADS=str(args.workers),
               PYSCF_CONFIG_FILE=os.devnull)
    dest = args.new_output_directory.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    ref = None
    rows = []
    schedule = [('control',old),('current',new),('previous',old)]
    for i in range(args.repeat):
        for label, root in (schedule if i%2 == 0 else schedule[::-1]):
            settings = env.copy()
            if label == 'control':
                settings.pop('AETHER_RUST_LIBRARY')
            data, row = run(root, args.case, dest, f'{label}-{i+1}', settings)
            if ref is None:
                ref = data
            row['matched'] = (data['job'] == ref['job']
                              and signature(data) == signature(ref)
                              and data['result']['deltaGapMeV'] == ref['result']['deltaGapMeV'])
            rows.append(row)
            (dest/'times.json').write_text(json.dumps(rows, indent=2)+'\n', encoding='utf8')
            if not row['matched']:
                raise ValueError(f"{label} result mismatch, see {dest}")
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
