"""End-to-end, no downloaded inputs. Run from source with both FP64 libraries."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import time

for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np

here = Path(__file__).resolve().parent
root = here.parent
states = ('clamped','H','D')


def run_case(case, output, reference=None):
    job=json.loads((here/('rust-'+case+'.json')).read_bytes())
    if not os.environ.get('AETHER_RADIAL_LIBRARY'):
        raise RuntimeError('Specify AETHER_RADIAL_LIBRARY for the common C reference')
    calculate=runpy.run_path(str(root/'bridge/periodic_neo.py'))['calculate']
    t,c=time.perf_counter(),time.process_time()
    r=calculate(job)
    seconds=time.perf_counter()-t
    cpu=time.process_time()-c
    acc=r['acceleration']
    assert r['converged'] and acc['nativeRadial'] and acc['nativeAxial']
    if os.environ.get('AETHER_RUST_LIBRARY'):
        assert acc['rustTileCalls'] and acc['rustWorkers']==int(os.environ.get('AETHER_RUST_THREADS','1'))
    else:
        assert acc['rustTileCalls']==0
    assert all(len(r[k]['sites'])==len(job['sites']) for k in ('H','D'))
    payload=json.dumps([r[k] for k in states],allow_nan=False,sort_keys=True).encode()
    summary={'wall':seconds,'cpu':cpu,'workers':acc['rustWorkers'],'rustTileCalls':acc['rustTileCalls'],
             'cycles':[len(r[k]['trace']) for k in states], 'deltaGapMeV':r['deltaGapMeV'],
             'statesSHA256':hashlib.sha256(payload).hexdigest()}
    with output.open('x',encoding='utf8') as f:
        json.dump(dict(job=job,summary=summary,result=r),f,allow_nan=False,indent=2)
    print(json.dumps(summary),flush=True)
    if reference:
        ref=json.loads(reference.read_bytes())
        assert ref['job']==job
        assert ref['summary']['statesSHA256']==summary['statesSHA256']
        assert r['deltaGapMeV']==ref['result']['deltaGapMeV']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=['ice','lih'])
    parser.add_argument('output',type=Path)
    parser.add_argument('--compare',type=Path)
    args=parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output file')
    run_case(args.case,args.output,args.compare)
