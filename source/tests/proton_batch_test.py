"""Numerical checks and an optional paired, single-thread proton benchmark.

Run normally for regression tests. Pass --compare OLD_TREE to time against a
checkout containing the earlier bridge and tools directories.
"""
import hashlib
import json
import os
from pathlib import Path
import runpy
import statistics
import sys
import time
import unittest

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'

import numpy as np

ROOT=Path(__file__).resolve().parents[1]


def example(name):
    return json.loads((ROOT/'examples'/(name+'.json')).read_bytes())


def anharmonic():
    # Six distinct quartic configurations exceed the eight-spectrum cache
    # with both masses, even though each temperature uses the same wells.
    params=example('pcet-anharmonic')['pcet']
    params.pop('temperature')
    p=params.pop('protonPotential')
    configs=[dict(params,protonPotential=dict(p,acceptorEV=[v*(1+i/100) for v in p['acceptorEV']]))
             for i in range(6)]
    obs=[dict(temperature=t,weightH=[1,2,3,4,5,6],weightD=[3,2,1,1,2,3])
         for t in (260,280,298.15,310,330)]
    return dict(configurations=configs,observations=obs)


def canonical(r):
    return json.dumps(r,sort_keys=True,allow_nan=False,separators=(',',':')).encode()


class ProtonBatch(unittest.TestCase):
    def test_bands(self):
        instanton=runpy.run_path(str(ROOT/'bridge/instanton.py'))
        rng=np.random.default_rng(907)
        mol=example('instanton')
        # Use mixed ordering, several transfer coordinates, a partial tile,
        # and a second case with no spectator modes.
        for indices in ([2,0,3,1],[0,1]):
            s=instanton['Surface']([mol['coordinates'][i] for i in indices],mol['couplings'])
            d=len(indices)
            path=rng.normal(size=(131,d))
            weighted=np.outer(1/np.sqrt(s.mass),1/np.sqrt(s.mass))
            for weight in (None,weighted):
                ref=np.zeros((d+1,d*len(path)),order='F')
                out=np.zeros_like(ref)
                row,col=np.tril_indices(d)
                for i,q in enumerate(path):
                    x=(q[s.t]-s.center[s.t])/s.scale
                    g=(q[s.m]-s.centers(x[None,:])[0])*s.force
                    jac=(s.drift-2*x[:,None]*s.shifts)/s.scale[:,None]
                    diag=(4*s.barrier*(3*x*x-1)+2*s.shifts@g)/s.scale**2
                    tt=s.laplacian/s.scale[:,None]/s.scale+(jac*s.force)@jac.T
                    h=np.zeros((d,d))
                    h[np.ix_(s.t,s.t)]=tt+np.diag(diag)
                    h[np.ix_(s.t,s.m)]=-jac*s.force
                    h[np.ix_(s.m,s.t)]=(-jac*s.force).T
                    h[s.m,s.m]=s.force
                    if weight is not None:h*=weight
                    ref[row-col,i*d+col]=h[row,col]
                instanton['_fill_bands'](out,s,path,weight)
                self.assertEqual(ref.tobytes(),out.tobytes())

    def test_rates(self):
        api=runpy.run_path(str(ROOT/'tools/pcet_series.py'))
        for data,cache in ((example('pcet-series'),'_probability_logs'),(anharmonic(),'_proton_spectrum')):
            fn=api['rate'].__globals__[cache]
            result=api['series'](data)
            self.assertEqual(fn.cache_info().misses,2*len(data['configurations']))
            for point,r in zip(data['observations'],result['rows']):
                fn.cache_clear()
                alone=api['series'](dict(data,observations=[point]))['rows'][0]
                self.assertEqual(canonical(alone),canonical(r))


def compare(old):
    import scipy
    out=dict(threads=1,numpy=np.__version__,scipy=scipy.__version__,python=sys.version,results={})
    for name in ('instanton','instanton-splitting','pcet-series','pcet-quartic-series'):
        pcet=name.startswith('pcet')
        spec=anharmonic() if name=='pcet-quartic-series' else example(name)
        source='tools/pcet_series.py' if pcet else 'bridge/instanton.py'
        pair=[runpy.run_path(str(base/source)) for base in (old,ROOT)]
        times=[[],[]]
        ref=None
        # One untimed warmup per revision. Clear spectral caches before
        # each complete measurement, including for the prior revision.
        for step,version in enumerate((0,1,0,1,1,0,0,1,1,0)):
            api=pair[version]
            if pcet:
                for key in ('_probability_logs','_proton_spectrum'):
                    f=api['rate'].__globals__[key]
                    if hasattr(f,'cache_clear'):f.cache_clear()
            run=api['series' if pcet else 'calculate']
            start=time.perf_counter()
            r=run(spec)
            dt=time.perf_counter()-start
            if step>=2:times[version].append(dt)
            r.pop('elapsedSeconds',None)
            assert pcet or r['converged']
            payload=canonical(r)
            if ref is None:ref=payload
            assert ref==payload,name
        old_s,new_s=map(statistics.median,times)
        out['results'][name]=dict(timings=times,oldSeconds=old_s,newSeconds=new_s,
                                  ratio=old_s/new_s,sha256=hashlib.sha256(ref).hexdigest())
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--compare':
        compare(Path(sys.argv[2]).resolve())
    else:
        unittest.main()
