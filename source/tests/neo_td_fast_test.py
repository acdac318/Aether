"""Fast NEO response checks and optional timing on freshly computed ground states."""
import argparse
import json
from pathlib import Path
import runpy
import statistics
import time
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib

BRIDGE = Path(__file__).resolve().parents[1] / 'bridge'
FAST = runpy.run_path(str(BRIDGE/'neo_td_fast.py'))
THEORY = runpy.run_path(str(BRIDGE/'theory.py'))
MC = THEORY['_engine']('multicomponent.py')['mean_field'].__globals__


def reference(name, basis):
    """Retain the in-memory argument list without serializing any solver objects."""
    if name=='water':
        geometry = [('O',0,0,0),('H',0,.757,.586),('H',0,-.757,.586)]
        sites = [2,3]
    else:
        geometry = [('O',0,0,0),('H',.957,0,0),('H',-.240,.927,0),
                    ('O',2.91,0,0),('H',3.38,.50,.67),('H',3.38,.50,-.67)]
        sites = [2]
    spec = dict(kind='NEO-TDDFT',method='pbe0',basis=basis,epc='epc17-2',
                atoms=[dict(el=a,x=x,y=y,z=z) for a,x,y,z in geometry],
                nuclei=[dict(atom=i,isotope='H') for i in sites],
                roots=3,cores=1,memoryMB=3072,maxCycle=150)
    captured = []
    def capture(*args):
        captured.extend(args)
        return MC['_response_standard'](*args)
    with patch.dict(MC,{'_response':capture}):
        info = THEORY['calculate'](spec,advanced=True)
    if not info['converged'] or not captured:
        raise AssertionError('Expected converged reference and response inputs')
    return captured,info


def compare(original, trial):
    if len(original)!=len(trial):
        raise AssertionError('Different numbers of roots')
    errors = dict(excitationEV=0.,oscillatorStrength=0.,nuclearMetrics=0.,transitionDipoleAU=0.)
    for a,b in zip(original,trial):
        if a['root']!=b['root'] or not b['residualHa']<2.e-9:
            raise AssertionError('Different root index or failed response residual')
        for key in errors:
            u,v = np.asarray(a[key]),np.asarray(b[key])
            if key=='transitionDipoleAU' and u@v<0:
                v = -v
            delta = float(np.max(np.abs(u-v)))
            if not delta<1.e-7:
                raise AssertionError((key,delta))
            errors[key] = max(errors[key],delta)
    return errors


class TestResponse(unittest.TestCase):
    def test_projected_and_dense(self):
        # A synthetic, non-degenerate coupled response with two grid contributions.
        rng = np.random.default_rng(411)
        no,nv,nn = 5,36,22
        n = no*nv
        m = np.diag(np.linspace(.4,2,n+nn))
        r = rng.normal(size=(n+nn,10))*.005
        p = m + r@r.T
        tiles = []
        dense = p.copy()
        for k in (4,1):
            o = rng.normal(size=(k,152,no))*.07
            v = rng.normal(size=(k,152,nv))*.07
            w = rng.normal(size=(k,k,152))*.01
            w += w.transpose(1,0,2)
            tiles.append((o,v,w))
            t = o[:,:,:,None]*v[0,:,None,:]
            t[1:] += o[0,:,:,None]*v[1:,:,None,:]
            t = t.reshape(k,152,n)
            dense[:n,:n] += np.einsum('xgi,xyg,ygj->ij',t,w,t,optimize=True)
        trials = rng.normal(size=(n+nn,4))
        np.testing.assert_allclose(FAST['_action'](tiles,trials),((dense-p)@trials)[:n],
                                   atol=1.e-13,rtol=0.)
        ref = MC['_casida'](.5*(dense+m),.5*(dense-m),3)
        w,plus,minus,res,stats = FAST['_roots'](m,p,3,tiles)
        self.assertLess(stats['responseMatvecs'],len(m))
        self.assertLess(res.max(),2.e-9)
        np.testing.assert_allclose(w,ref[0],rtol=0.,atol=1.e-10)
        np.testing.assert_allclose(np.abs(plus.T@ref[2]),np.eye(3),atol=1.e-8,rtol=0.)
        np.testing.assert_allclose(np.abs(minus.T@ref[1]),np.eye(3),atol=1.e-8,rtol=0.)

    def test_unstable(self):
        for a,b in ((1.e-11,1.),(1.,-1.),(1.,1.e-14)):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):
                FAST['_roots'](np.diag([a,1.]),np.diag([b,1.]),1)

    def test_water(self):
        args,ref = reference('water','6-31g')
        fast,stats = MC['_response'](*args[:-1],'mo')
        self.assertEqual(stats['responseKernel'],'in-core-mo')
        compare(ref['states'],fast)
        with patch.object(args[0],'max_memory',1):
            fallback,stats = MC['_response'](*args[:-1],'mo')
            self.assertIn('responseFallback',stats)
            compare(ref['states'],fallback)
        _,stats = MC['_response'](*args[:-1],'direct')
        self.assertNotIn('responseKernel',stats)


def benchmark(name,basis,repeats):
    start = time.perf_counter()
    args,ref = reference(name,basis)
    elapsed = time.perf_counter()-start
    times = {'0':[],'1':[]}
    errors = None
    for i in range(repeats):
        for mode in ('01' if i%2==0 else '10'):
            t = time.perf_counter()
            states,stats = MC['_response'](*args[:-1],'mo' if mode=='1' else 'auto')
            times[mode].append(time.perf_counter()-t)
            if mode=='1':
                if 'responseKernel' not in stats:
                    raise RuntimeError(stats)
                check = compare(ref['states'],states)
                errors = check if errors is None else {k:max(errors[k],check[k]) for k in check}
                fast_stats = stats
    print(json.dumps(dict(system=name,basis=basis,cores=lib.num_threads(),referenceTotalSeconds=elapsed,
                          initialEnergyHa=ref['energyHa'],standardSolver=ref['responseSolver'],
                          fast=fast_stats,standardSeconds=times['0'],fastSeconds=times['1'],
                          speedup=statistics.median(times['0'])/statistics.median(times['1']),
                          maxAbsDelta=errors),indent=2))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--benchmark',choices=['water','dimer'])
    parser.add_argument('--basis',default='6-31g')
    parser.add_argument('--repeats',type=int,default=3)
    options = parser.parse_args()
    if options.benchmark:
        benchmark(options.benchmark,options.basis,options.repeats)
    else:
        unittest.main(argv=[__file__])
