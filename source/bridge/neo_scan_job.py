"""Isolated desktop worker for fixed-direction, one-atom H/D scans."""

import contextlib
import json
import math
import os
from pathlib import Path
import sys
import time

# -I excludes the script directory. Only restore the trusted bridge, never the
# study directory. Spawned workers must be able to import _scan_chunk by name.
if __package__:
    from .isotope_pcet import _molecular_inputs, check, neo_scan, number
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from isotope_pcet import _molecular_inputs, check, neo_scan, number


def scan_frames(atoms, scan, workers, memory):
    check(isinstance(scan, dict) and scan.keys() == {'fixed', 'moving', 'start', 'stop', 'points'},
          'Specify the fixed and moving atom, start and stop distances and point count')
    fixed = number(scan['fixed'], 1, len(atoms), 'fixed atom', True) - 1
    moving = number(scan['moving'], 1, len(atoms), 'moving atom', True) - 1
    check(fixed != moving, 'Choose two different atoms')
    start = number(scan['start'], 0, 20000, 'start distance')
    stop = number(scan['stop'], 0, 20000, 'stop distance')
    check(start != stop and min(start, stop) > .45, 'Choose distinct distances above 0.45 Å')
    # Avoid allocating the full set of requested frames before checking that
    # the paired reports and coordinates can fit in the desktop response.
    report_bytes = min(64 * 1024**2, memory * 1024**2 // 16)
    points = number(scan['points'], max(2, workers), report_bytes // (2048 + 112 * len(atoms)),
                    'points within the scan response budget', True)
    origin = [atoms[fixed][k] for k in 'xyz']
    offset = [atoms[moving][k] - x for k, x in zip('xyz', origin)]
    length = math.hypot(*offset)
    check(length > 1.e-10, 'The selected atoms have no initial distance')
    distances = [start + (stop - start) * (i / (points - 1)) for i in range(points)]
    distances[-1] = stop
    frames = []
    for index, distance in enumerate(distances):
        frame = list(atoms)
        xyz = [x + dx * distance / length for x, dx in zip(origin, offset)]
        check(all(abs(x) < 10000 for x in xyz) and all(
            math.dist(xyz, [a[k] for k in 'xyz']) > .45 for j, a in enumerate(atoms) if j != moving),
            f'Overlapping or out-of-range coordinates at point {index+1}')
        frame[moving] = dict(atoms[moving], **dict(zip('xyz', xyz)))
        frames.append(frame)
    return frames, distances


def calculate(job):
    start = time.perf_counter()
    keys = {'kind', 'name', 'atoms', 'charge', 'multiplicity', 'method', 'sites', 'basis',
            'distance', 'workers', 'cores', 'memoryMB', 'maxSeconds', 'maxCycle',
            'shareFixed', 'startMethod', 'acceptance', 'scanId'}
    check(isinstance(job, dict) and job.keys() <= keys and job.get('kind') == 'NEO-SCAN',
          'Unexpected NEO-HF scan request')
    check(isinstance(job.get('name', ''), str) and len(job.get('name', '')) <= 160,
          'Use a short scan name')
    atoms, sites, basis = job.get('atoms'), job.get('sites'), job.get('basis')
    seconds = number(job.get('maxSeconds'), 1, 2**53-1, 'maxSeconds', True)
    total = number(job.get('cores'), 1, 2**53-1, 'cores', True)
    memory = number(job.get('memoryMB'), 256, 2**53-1, 'memoryMB', True)
    workers = number(job.get('workers'), 1, total, 'workers', True)
    threads = number(total // workers, 1, 64, 'cores per worker', True)
    per_worker = number(memory // workers, 256, 65536, 'memory per worker', True)
    method = job.get('startMethod')
    check(method in (None, 'spawn') or (method == 'fork' and sys.platform == 'linux' and threads == 1),
          'Fork requires Linux with one core per worker')
    share = job.get('shareFixed')
    check(share is None or type(share) is bool, 'Choose automatic, enabled or disabled sharing')
    acceptance = job.get('acceptance', 'state')
    check(acceptance in ('state', 'energy'), 'Choose state or energy acceptance')
    # Set native thread limits before importing PySCF, including in the driver.
    for key in ('MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'OMP_THREAD_LIMIT',
                'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[key] = str(threads)
    charge, cycles, *_ = _molecular_inputs(dict(job, memoryMB=per_worker), atoms, sites, basis)
    frames, distances = scan_frames(atoms, job.get('distance'), workers, memory)
    result = neo_scan(frames, sites, basis=basis, charge=charge, workers=workers, cores=threads,
                      memoryMB=per_worker, maxCycle=cycles, maxSeconds=seconds, energy_only=True,
                      share_fixed=share, start_method=method, energy_options={'accept': acceptance})
    warnings = []
    if acceptance == 'energy':
        warnings.append('Energy-only verification permits a larger density residual. Use state verification for densities.')
    for point, distance in zip(result['points'], distances):
        point['distanceAngstrom'] = distance
        warnings.extend(point['warnings'])
    execution = dict(coresPerWorker=threads, memoryPerWorkerMB=per_worker, acceptance=acceptance,
                     requestedStartMethod=method, requestedShareFixed=share, totalCores=total,
                     totalMemoryMB=memory, scanSeconds=result['elapsedSeconds'])
    for key in ('workers', 'requestedWorkers', 'sharedFixed', 'startMethod', 'shareReason', 'recovery'):
        execution[key] = result[key]
    result.update(kind='NEO-SCAN', method='NEO-HF', atoms=atoms, sites=sites, basis=basis,
                  charge=charge, distance=job['distance'], execution=execution,
                  converged=all(p['neo'][s]['converged'] for p in result['points'] for s in ('H', 'D')),
                  warnings=list(dict.fromkeys(warnings)), elapsedSeconds=time.perf_counter()-start)
    return result


if __name__ == '__main__':
    try:
        raw = sys.stdin.buffer.read(128001)
        check(len(raw) <= 128000, 'Scan input exceeds the Research payload limit')
        with contextlib.redirect_stdout(sys.stderr):
            report = calculate(json.loads(raw.decode('utf-8')))
        print(json.dumps(report, allow_nan=False, separators=(',', ':')))
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        sys.exit(1)
