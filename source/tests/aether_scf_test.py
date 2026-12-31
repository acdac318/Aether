"""Molecular SCF regression, including instability and branch discrimination."""
import json
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

from pathlib import Path
import runpy
import unittest
from unittest.mock import Mock, patch
import numpy as np
from pyscf import dft, gto, scf

ROOT=Path(__file__).resolve().parents[1]
a=runpy.run_path(str(ROOT/'bridge/aether_scf.py'))
jobs=runpy.run_path(str(ROOT/'bridge/jobs.py'))
water='O 0 0 0; H 0 .756 .586; H 0 -.756 .586'


def method(xyz=water,basis='sto-3g',spin=0):
    m=gto.M(atom=xyz,basis=basis,spin=spin,verbose=0,max_memory=1024)
    f=scf.UHF(m) if spin else scf.RHF(m)
    f.conv_tol=1.e-10
    f.max_cycle=100
    return f


class TestSCF(unittest.TestCase):
    def test_packed(self):
        for basis in ('sto-3g','6-31g','cc-pvdz'):
            mf=method(basis=basis)
            n=mf.mol.nao
            dm=np.random.default_rng(16).normal(size=(n,n))
            dm+=dm.T
            direct=mf.get_veff(dm=dm)
            np.testing.assert_allclose(a['packed_rhf'](mf)(mf.mol,dm),direct,atol=2e-11,rtol=0)

    def test_open_shell_pair_map(self):
        mf=method('N 0 0 0; O 0 0 1.15','cc-pvdz',1)
        n=mf.mol.nao
        dm=np.random.default_rng(16).normal(size=(2,n,n))
        dm=dm+dm.transpose(0,2,1)
        fast=a['packed_uhf'](mf)
        for density in [dm,dm.sum(0),dm[::-1]]:
            np.testing.assert_allclose(fast(mf.mol,density),mf.get_veff(dm=density),
                                       atol=2e-11,rtol=0)
        self.assertIsNone(a['packed_uhf'](mf.density_fit()))
        mf.max_memory=.01
        self.assertIsNone(a['packed_uhf'](mf))

    def test_radical_occupied_space(self):
        # Equivalent energies can hide a rotated pi orbital.
        def solve(fast):
            mf=method('N 0 0 0; O 0 0 1.15','cc-pvdz',1)
            return a['solve'](mf,fast_pairs=fast,target='reference')[0]
        ref,mf=solve(False),solve(True)
        self.assertTrue(ref.converged and mf.converged)
        self.assertLess(abs(ref.e_tot-mf.e_tot),1.e-10)
        np.testing.assert_allclose(ref.make_rdm1(),mf.make_rdm1(),atol=1.e-7,rtol=0)

    def test_classification(self):
        for data,cosine,expected in [([1,.8],-.95,'oscillating'),([1,2,4],0,'diverging'),
           ([1,.95,.94,.92,.89],1,'stalled'),([1,.3,.1],0,'contracting')]:
            self.assertEqual(a['trend'](data,cosine,.2,1e-6)[0],expected)
        self.assertGreater(a['trend']([1,.5],0,.01,1e-6)[2],a['trend']([1,.5],0,1.,1e-6)[2])
        mix=a['Mixer'](5)
        for k in range(8):
            v,n=mix.update(np.eye(3),np.ones(9)*.5**k,'contracting')
            self.assertEqual(n,1)
            self.assertTrue(np.isfinite(v).all())

    def test_uhf(self):
        for element,spin,r in [('N',1,1.18),('O',2,1.21)]:
            xyz=f'{element} 0 0 0; O 0 0 {r}'
            ref=method(xyz,spin=spin).run()
            mf,h,rep=a['solve'](method(xyz,spin=spin))
            self.assertTrue(mf.converged and rep['converged'] and ref.converged)
            self.assertLess(abs(h[-1]-ref.e_tot),1e-8)
            self.assertAlmostEqual(mf.spin_square()[0],ref.spin_square()[0],places=4)
            self.assertEqual(rep['state'],'unchecked')

    def test_grid(self):
        for xc in ['PBE','PBE0']:
            mol=method().mol
            def setup():
                mf=dft.RKS(mol,xc=xc)
                mf.grids.level=0
                mf.conv_tol=1e-10
                return mf
            r=setup().run()
            mf,h,rep=a['solve'](setup(),target='response')
            self.assertTrue(mf.converged and r.converged)
            self.assertGreater(rep['reusedGridPasses'],0)
            self.assertAlmostEqual(h[-1],r.e_tot,places=8)
            self.assertLessEqual(rep['gradientTolerance'],1e-6)
            self.assertFalse('get_fock' in mf.__dict__)
            self.assertTrue(rep['trace'][-1]['verification'])
            self.assertEqual(rep['trace'][-1]['shiftHa'],0.)

    def test_unstable(self):
        _,_,r=a['solve'](method('H 0 0 0; H 0 0 2'),mode='verify')
        self.assertTrue(r['converged'])
        self.assertIs(r['externalStable'],False)
        self.assertIn('unstable',r['warnings'])

    def test_search(self):
        from pyscf import lib
        previous = lib.num_threads()
        maps=Mock(wraps=a['_pair_maps'])
        with patch.dict(a['solve'].__globals__,_pair_maps=maps):
            mf,h,r=a['solve'](method(),mode='search',cores=2)
        self.assertEqual(lib.num_threads(), previous)
        maps.assert_called_once()
        self.assertTrue(r['sharedPairs'])
        self.assertTrue(r['converged'])
        self.assertTrue(all(x['overlap']>.99999 for x in r['branches']))
        self.assertEqual(r['workers'],2)
        self.assertEqual(r['state'],'tested')
        self.assertEqual(len(set(x['seed'] for x in r['branches'])),2)
        json.dumps(r,allow_nan=False)

    def test_memory_and_reset(self):
        memory=a['PathMemory']()
        for i in range(5):
            f=method(f'Li 0 0 0;H 0 0 {1.5+i*.02}')
            f,h,r=a['solve'](f,memory=memory)
            self.assertTrue(f.converged)
            if i>=3:
                self.assertEqual(r['seed'],'ridge')
                self.assertGreater(r['referenceOverlap'],.99)
        self.assertIsNone(memory.guess(method())[0])
        self.assertEqual(len(memory.history.entries),0)

    def test_nonconvergence(self):
        f=method()
        f.max_cycle=1
        _,_,r=a['solve'](f,mode='verify')
        self.assertFalse(r['converged'])
        self.assertIn('unconverged',r['warnings'])
        self.assertIsNone(r['internalStable'])

    def test_posthf_and_validation(self):
        spec=dict(engine='pyscf',name='water',atoms=[dict(el=e,x=0.,y=y,z=z) for e,y,z in
                 [('O',0.,0.),('H',.756,.586),('H',-.756,.586)]],basis='sto-3g',charge=0,
                 multiplicity=1,task='sp',cores=1,memoryMB=1024,pyscf=dict(convTol=1e-10))
        for method_name in ('mp2','ccsd'):
            spec.update(method=method_name)
            ref=jobs['run'](spec,verbose=0)
            result=jobs['run'](dict(spec,pyscf=dict(aetherSCF='auto',convTol=1e-10)),verbose=0)
            self.assertAlmostEqual(result['energy'],ref['energy'],places=8)
            self.assertEqual(result['execution']['aether']['target'],'reference')
        for change in (dict(levelShift=.1),dict(newton=True),dict(device='gpu'),dict(adaptiveSCF=True)):
            with self.assertRaises(ValueError):
                jobs['validate'](dict(spec,pyscf=dict(aetherSCF='verify',**change)))


if __name__=='__main__':
    unittest.main()
