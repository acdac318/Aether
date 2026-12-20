"""Guarded Gamma projector reuse, Ewald image tables and paired wall times.

python tests/periodic_speed_100.py
python tests/periodic_speed_100.py --previous old/bridge --repeats 5
Append --wide or --lih to include 81^3 jobs. Set native paths as documented.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import statistics
import time
import unittest

for variable in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[variable]='1'

import numpy as np
from scipy.special import erfc

ROOT=Path(__file__).resolve().parents[1]
NEO=runpy.run_path(str(ROOT/'bridge'/'periodic_neo.py'))
hydrogen=runpy.run_path(str(ROOT/'tests'/'periodic_dc_test.py'))['hydrogen']
LABELS=('clamped','H','D')


def cell(n=2,distortion=0.,compact=False):
    j=hydrogen([1,n,1],True)
    j['bands']['atoms'][1]['z']+=distortion
    if not compact:
        j.update(gammaKernel='stream',radialMode='stream',electronicSolver='full')
    return j


def compare(a,b):
    assert a['fftMesh']==b['fftMesh'] and a['mesh']==b['mesh']
    assert a['converged'] and b['converged']
    metrics={'shiftMeV':abs(a['deltaGapMeV']-b['deltaGapMeV'])}
    def check(k,x,y):
        value=float(np.max(np.abs(np.subtract(x,y))))
        assert math.isfinite(value)
        metrics[k]=max(metrics.get(k,0.),value)
    for label in LABELS:
        x,y=a[label],b[label]
        assert len(x['trace'])==len(y['trace']),(label,len(x['trace']),len(y['trace']))
        for s in (x,y):
            assert s['nuclearResidualHa']<1e-8
            assert s['trace'][-1]['residualHa']<10*a['settings']['toleranceHa']
        for k in ('energyHa','gapEV','electrons'):
            check(k,x[k],y[k])
        for q,r in zip(x['trace'],y['trace'],strict=True):
            check('traceHa',q['energyHa'],r['energyHa'])
            check('residualHa',q['residualHa'],r['residualHa'])
        for q,r in zip(x['points'],y['points'],strict=True):
            assert q['k']==r['k']
            check('bandsEV',q['energiesEV'],r['energiesEV'])
        if label!='clamped':
            check('densityL1',x['densityChangeL1'],y['densityChangeL1'])
            for q,r in zip(x['sites'],y['sites'],strict=True):
                assert q['atom']==r['atom']
                for k in ('rmsA','radialFourthMomentA4','normalization'):
                    check(k,q[k],r[k])
    limits={'energyHa':1e-9,'bandsEV':1e-7,'gapEV':1e-7,'shiftMeV':1e-5,
            'traceHa':1e-8,'residualHa':1e-7}
    for k,value in metrics.items():
        assert value<limits.get(k,1e-8),(k,value)
    return metrics


class Invariance(unittest.TestCase):
    def test_certificate(self):
        valid=NEO['_occupied_invariant']
        s=np.diag([2.,2.,0.,0.])
        v=np.array([-1.,-1.,1.,2.])
        f=np.diag(v)
        self.assertEqual(valid(f,v,2,s,s),(0.,0.))
        for delta in (0.,1e-10):
            e=np.array([-2.,-delta,0.,3.])
            self.assertIsNone(valid(np.diag(e),e,2,s,s))
        self.assertIsNone(valid(f,v,2,s,2*np.eye(4)-s))
        f[1,2]=f[2,1]=1e-12
        self.assertIsNone(valid(f,v,2,s,s))
        self.assertIsNone(valid(f,v,2,s,np.full_like(s,np.nan)))

    def test_shell_table(self):
        rng=np.random.default_rng(51)
        for n in (4,7,12):
            s2=NEO['radial_basis'](np.geomspace(.8,500.,n))[2]
            correction=NEO['_image_correction'](s2,4<<20)
            self.assertIsNone(NEO['_image_correction'](s2,1000))
            width=np.sqrt(2*(s2[:,None]+s2[None,:]))
            for d in (np.array([1.,1.,np.nextafter(1.,2.)]),rng.uniform(.81,12.,67)):
                expected=-np.sum(erfc(d[:,None,None]/width)/d[:,None,None],axis=0)
                np.testing.assert_array_equal(correction(d),expected)

    def test_stationary_and_distorted(self):
        from unittest.mock import patch
        for job in (cell(),cell(2,.08),cell(1,compact=True)):
            with patch.dict(os.environ,AETHER_STATIONARY_GAMMA='off'):
                baseline=NEO['calculate'](job)
            with patch.dict(os.environ,AETHER_STATIONARY_GAMMA='auto'):
                result=NEO['calculate'](job)
            compare(baseline,result)
            if job['bands']['atoms'][1]['z']!=1.50:
                self.assertEqual(result['acceleration']['stationaryMap']['hits'],0)
                self.assertGreater(result['H']['densityChangeL1'],1e-7)
            else:
                self.assertGreater(result['acceleration']['stationaryMap']['hits'],0)


def benchmark(previous,args):
    old=runpy.run_path(str(previous/'periodic_neo.py'))
    cases={'H2':cell(1),'H4':cell(),'asymmetric H4':cell(2,.08),'H6':cell(3)}
    if args.kmesh:
        for mesh in ([1,1,2],[1,2,2],[2,2,2]):
            job=dict(hydrogen([1,1,1],True),radialMode='stream')
            job['bands']['mesh']=mesh
            cases['H2 '+str(mesh)]=job
    if args.wide:
        cases['H4 81^3']=dict(cell(),fftMesh=[81]*3,cores=4)
    if args.lih:
        cases['LiH']=json.loads((ROOT/'tests/rust-lih.json').read_text(encoding='utf8'))
    for name,job in cases.items():
        os.environ['AETHER_RUST_THREADS']=str(job['cores'])
        elapsed=[[],[]]
        cpu=[[],[]]
        out=[None,None]
        checks=[set(),set()]
        for trial in range(args.repeats+1):
            for side in (trial%2,1-trial%2):
                start=time.perf_counter()
                c=time.process_time()
                r=(old,NEO)[side]['calculate'](job)
                dt=time.perf_counter()-start
                ct=time.process_time()-c
                if trial:
                    elapsed[side].append(dt)
                    cpu[side].append(ct)
                out[side]=r
                checks[side].add(hashlib.sha256(json.dumps([r[s] for s in LABELS],sort_keys=True,allow_nan=False).encode()).hexdigest())
            errors=compare(*out)
        assert len(checks[0])==len(checks[1])==1
        if args.strict:assert checks[0]==checks[1],name
        now=out[1]
        timing=list(map(statistics.median,elapsed))
        print(json.dumps(dict(test=name,mesh=now['fftMesh'],cores=job['cores'],
                  cycles=[len(now[s]['trace']) for s in LABELS],wall=elapsed,cpu=cpu,
                  medianWall=timing,medianCPU=list(map(statistics.median,cpu)),ratio=timing[0]/timing[1],
                  matchedBytes=checks[0]==checks[1],differences=errors,
                  reuse=now['acceleration']['stationaryMap'],
                  aoBytes=now['acceleration']['cachedAOBytes'])),flush=True)


def stages(previous,repeats):
    """Separate ordered-image compression from map and XC reuse."""
    from unittest.mock import patch
    old=runpy.run_path(str(previous/'periodic_neo.py'))
    for n in (1,2,4,8):
        job=cell(n)
        lat=np.diag([1,n,1])*2.25/.529177
        centers=np.asarray([[a[x] for x in 'xyz'] for a in job['bands']['atoms']])/.529177
        for size in (4,7):
            s2=NEO['radial_basis']([2**i for i in range(1,size+1)])[2]
            for fun in ('ion_terms','sparse_ions'):
                args=lat,centers,np.ones(n*2),list(range(2*n)),s2
                if fun=='sparse_ions':args+=256<<20,lambda:None
                ref=old[fun](*args)
                elapsed=[[],[]]
                for i in range(repeats):
                    for k in (i%2,1-i%2):
                        t=time.perf_counter()
                        result=(old,NEO)[k][fun](*args)
                        elapsed[k].append(time.perf_counter()-t)
                        np.testing.assert_array_equal(ref[0],result[0])
                        if fun=='sparse_ions':
                            np.testing.assert_array_equal(ref[1].toarray(),result[1].toarray())
                        else:
                            np.testing.assert_array_equal(ref[1],result[1])
                print(json.dumps(dict(stage=fun,sites=n*2,exponents=size,
                      medianSeconds=list(map(statistics.median,elapsed)))),flush=True)
    for dx in (0.,.08):
        # Counterbalanced switches at fixed input, with all other changes on.
        job=cell(2,dx)
        elapsed=[[] for _ in range(4)]
        configs=[dict(AETHER_RUST_XC=x,AETHER_STATIONARY_GAMMA=y)
                 for x in ('off','auto') for y in ('off','auto')]
        reference=old['calculate'](job)
        for i in range(1+repeats):
            for k in range(4):
                side=(k+i)%4
                with patch.dict(os.environ,**configs[side]):
                    t=time.perf_counter()
                    r=NEO['calculate'](job)
                    if i:elapsed[side].append(time.perf_counter()-t)
                compare(reference,r)
        print(json.dumps(dict(stage='occupied and XC',displacement=dx,configs=configs,
                              medianSeconds=list(map(statistics.median,elapsed)))),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--previous',type=Path)
    parser.add_argument('--repeats',type=int,default=5)
    parser.add_argument('--wide',action='store_true')
    parser.add_argument('--lih',action='store_true')
    parser.add_argument('--kmesh',action='store_true')
    parser.add_argument('--strict',action='store_true',help='Require identical states using the original XC and projector route')
    parser.add_argument('--stages',action='store_true',help='Time paired dense/sparse image sums and four switch combinations')
    args=parser.parse_args()
    if args.previous:
        if args.repeats<1:parser.error('Use a positive repeat count')
        if args.strict and args.stages:parser.error('Cannot vary routes in strict mode')
        if args.strict:os.environ.update(AETHER_RUST_XC='off',AETHER_STATIONARY_GAMMA='off')
        if args.stages:stages(args.previous,args.repeats)
        else:benchmark(args.previous,args)
    else:
        unittest.main(argv=['periodic_speed_100'])

