import json
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import os
import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh

ROOT=Path(__file__).resolve().parents[1]
solver=runpy.run_path(str(ROOT/'bridge/vibrational_mps.py'))
calculate=solver['calculate']


def job(n=3,d=7):
    spec=json.loads((ROOT/'examples/vibrational-mps.json').read_text(encoding='utf-8'))
    spec.update(gridPoints=d,modes=spec['modes'][:n],couplingsEVPerA2=[-1.1]*(n-1),
                extentA=.8,bondDimensions=[1,d],sweeps=2)
    return spec


def full_reference(spec):
    """Independent tiny matrix via SciPy DST-I and explicit tensor products."""
    n=len(spec['modes'])
    d=spec['gridPoints']
    assert d**n<=512
    a=spec['extentA']
    q=np.linspace(-a,a,d+2)[1:-1]
    levels=np.arange(1,d+1)
    t=dst(np.eye(d),type=1,norm='ortho')
    base=np.eye(d)
    terms=[]
    for site,mode in enumerate(spec['modes']):
        speed=.6582119569**2/(2*103.64269653*mode['massU'])
        local=t.T@np.diag(speed*(np.pi*levels/(2*a))**2)@t
        local+=np.diag(np.polyval(mode['localEV'][::-1],q))
        op=np.array([[1.]])
        for i in range(n):
            op=np.kron(op,local if site==i else base)
        terms.append(op)
    coordinates=np.array(np.meshgrid(*([q]*n),indexing='ij')).reshape(n,-1)
    interaction=np.zeros(d**n)
    for i,coupling in enumerate(spec['couplingsEVPerA2']):
        interaction+=coupling*coordinates[i]*coordinates[i+1]
    e,v=eigh(sum(terms)+np.diag(interaction),subset_by_index=[0,0])
    weights=(v[:,0]**2).reshape([d]*n)
    return e[0],[weights.sum(axis=tuple(j for j in range(n) if i!=j)) for i in range(n)]


class VibrationalMPSTest(unittest.TestCase):
    def test_direct_block_assembly(self):
        rng=np.random.default_rng(144)
        for k,d in [(1,7),(3,5),(4,11)]:
            env=rng.normal(size=(2,k,k))
            local=rng.normal(size=(d,d))
            grid=rng.normal(size=d)
            for g in (-.8,0.,.4):
                expected=np.kron(env[0],np.eye(d))+np.kron(np.eye(k),local)
                expected+=g*np.kron(env[1],np.diag(grid))
                for left in (True,False):
                    h,q=solver['extend'](env,local,grid,g,left)
                    ref=expected if left else expected.reshape(k,d,k,d).transpose(1,0,3,2).reshape(k*d,k*d)
                    np.testing.assert_array_equal(h,ref)
                    np.testing.assert_array_equal(q,np.tile(grid,k) if left else np.repeat(grid,k))

    def test_pair_ground_state_and_rejection(self):
        rng=np.random.default_rng(411)
        def block(n):
            x=np.linalg.qr(rng.normal(size=(n,n)))[0]
            return (x*np.arange(1,n+1))@x.T,x
        a,x=block(7)
        b,y=block(9)
        l,r=np.linspace(-.5,.5,7),np.linspace(-.6,.6,9)
        for g in (-1.,0.,.9):
            h=np.kron(a,np.eye(9))+np.kron(np.eye(7),b)+g*np.diag(np.kron(l,r))
            ref,v=eigh(h,subset_by_index=[0,0])
            seed=np.kron(x[:,0],y[:,0])
            root=solver['_pair_root'](a,b,l,r,g,seed,h.__matmul__,1e-11,lambda:None)
            self.assertIsNotNone(root)
            state,res=root
            self.assertLess(res,1e-12)
            self.assertAlmostEqual(state@h@state,ref[0],delta=2e-13)
            self.assertGreater(abs(state@v[:,0]),1.-1e-13)
        # An exact excited eigenvector has zero residual but must fail.
        h=np.diag([0.,1.,2.])
        q=np.zeros(3)
        excited=np.eye(9)[1]
        self.assertIsNone(solver['_pair_root'](h,h,q,q,.1,excited,lambda z:z,1e-11,lambda:None))
        self.assertIsNone(solver['_pair_root'](h*0,h,q,q,0.,excited,lambda z:z,1e-11,lambda:None))

    def test_turnaround_reuses_untruncated_pair(self):
        spec=dict(job(2,9),bondDimensions=[1,3,9])
        exact,p=full_reference(spec)
        with patch.dict(os.environ,AETHER_MPS_PAIR='1'):
            result=calculate(spec)
        self.assertEqual(result['statistics']['verifiedPairs'],1)
        self.assertEqual(result['statistics']['reusedPairs'],11)
        self.assertGreater(result['sweeps'][0]['energyEV'],exact+1e-4)
        self.assertAlmostEqual(result['energyEV'],exact,delta=1e-12)
        for obs,ref in zip(result['marginals'],p):
            np.testing.assert_allclose(obs['probability'],ref,atol=1e-11,rtol=0)

    def test_cold_lanczos_fallback(self):
        spec=job(3,7)
        with patch.dict(os.environ,AETHER_MPS_PAIR='0'):
            ref=calculate(spec)
        with patch.dict(os.environ,AETHER_MPS_PAIR='1'), patch.dict(
                calculate.__globals__,_pair_root=lambda *a:None):
            trial=calculate(spec)
        self.assertEqual(trial['statistics']['pairTrials'],2)
        self.assertEqual(trial['statistics']['verifiedPairs'],0)
        for key in ('sweeps','energyEV','marginals','converged','physicalConvergence'):
            self.assertEqual(ref[key],trial[key])

    def test_quartic_three_mode_reference(self):
        spec=job()
        spec['modes'][1]['localEV']=[.01,.08,-.2,.15,4.]
        spec['couplingsEVPerA2']=[-.8,.5]
        exact,marginals=full_reference(spec)
        o=calculate(spec)
        self.assertIsNone(o['harmonicReference'])
        self.assertGreater(o['sweeps'][1]['energyEV'],exact+1e-4)
        self.assertLess(abs(o['energyEV']-exact),1e-10)
        for actual,reference in zip(o['marginals'],marginals):
            np.testing.assert_allclose(actual['probability'],reference,atol=2e-9,rtol=0.)
        json.dumps(o,allow_nan=False)

    def test_two_modes(self):
        spec=job(2,9)
        spec['modes'][0]['localEV']=[.3,-.25,2.,0,0]
        self.assertAlmostEqual(calculate(spec)['energyEV'],full_reference(spec)[0],places=10)

    def test_grid_refinement_and_bond_error(self):
        spec=job(3,9)
        coarse=calculate(spec)
        spec.update(gridPoints=19,bondDimensions=[1,4,8])
        fine=calculate(spec)
        self.assertLess(abs(fine['harmonicReference']['differenceEV']),
                        abs(coarse['harmonicReference']['differenceEV']))
        self.assertLess(abs(fine['harmonicReference']['differenceEV']),2e-6)
        self.assertGreater(fine['sweeps'][1]['maxDiscardedWeight'],1e-4)
        self.assertLess(fine['sweeps'][-1]['maxDiscardedWeight'],1e-10)

    def test_large_product_space(self):
        spec=job(8,13)
        spec.update(bondDimensions=[1,3],sweeps=1)
        out=calculate(spec)
        self.assertEqual(int(out['statistics']['productDimension']),13**8)
        self.assertLess(out['statistics']['largestLocalVector'],2000)
        self.assertFalse(out['converged'])
        self.assertEqual(out['physicalConvergence'],'unresolved')

    def test_guards(self):
        for opts in [dict(modes=[]),dict(gridPoints=0),dict(couplingsEVPerA2=[0]),
                     dict(gridPoints=65,bondDimensions=[64],memoryMB=128),dict(extentA=float('nan')),
                     dict(bondDimensions=[4,2]),dict(gridPoints=1.5),dict(full=True)]:
            with self.assertRaises(ValueError):
                calculate({**job(),**opts})


if __name__=='__main__':
    unittest.main()
