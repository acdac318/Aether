"""Time independent reports and a shared optical sweep on a saved opticalBulk result."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
from statistics import median
from time import perf_counter

for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'

import numpy as np

bridge = Path(__file__).resolve().parents[1]/'bridge/optical_bulk.py'
optical = runpy.run_path(str(bridge))


def benchmark(kernel, samples, variable):
    controls = [
        dict(polarization=[math.sin(t),0,math.cos(t)], samples=samples,
             widthEV=.08+.01*i if variable else .15, energyRangeEV=[0,35])
        for i,t in enumerate(map(math.radians,range(0,180,5)))
    ]

    def run(grouped):
        if grouped:
            return optical['sweep'](kernel,controls)
        return (optical['calculate'](dict(kind='opticalBulk',kernel=kernel,**c))
                for c in controls)

    # Warm up both paths. Compare all fields except the clock, including dark states.
    digest = hashlib.sha256()
    for a,b in zip(run(False),run(True),strict=True):
        a.pop('elapsedSeconds')
        b.pop('elapsedSeconds')
        encoded = json.dumps(a,allow_nan=False).encode()
        if encoded != json.dumps(b,allow_nan=False).encode():
            raise AssertionError('Optical sweep changed a numerical result')
        digest.update(encoded)
    timings = [[],[]]
    for grouped in (0,1,1,0,1,0,0,1)*2:
        start = perf_counter()
        count = sum(1 for _ in run(grouped))
        timings[grouped].append(perf_counter()-start)
        if count!=len(controls):
            raise AssertionError('Missing report')
    separate, shared = map(median,timings)
    return dict(samples=samples,conditions=controls,reportsSHA256=digest.hexdigest(),
                individualSeconds=timings[0],sweepSeconds=timings[1],
                individualMedian=separate,sweepMedian=shared,speedup=separate/shared)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    args = parser.parse_args()
    kernel = json.loads(args.input.read_bytes())['kernel']
    stats = dict(kernel=kernel,threads=1,numpy=np.__version__,
                 runs=[benchmark(kernel,n,variable) for n,variable in
                       ((351,False),(2048,False),(351,True))])
    print(json.dumps(stats,allow_nan=False))
