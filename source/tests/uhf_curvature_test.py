"""Verify strict UHF displacement solves, curvature and saddle recovery."""
import os
import runpy
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf, __version__
from pyscf.soscf import newton_ah

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/'bridge/jobs.py'))
check = runpy.run_path(str(root/'bridge/study_checks.py'))['_molecular_result']


@unittest.skipUnless(__version__ == '2.15.1', "PySCF internals guarded")
class Curvature(unittest.TestCase):
    def test_rank_and_restore(self):
        rng = np.random.default_rng(91)
        cls = jobs['_relative_cdiis_type'](scf.diis.CDIIS)
        values = rng.normal(size=(5,10))
        residual = rng.normal(size=(5,10))
        residual[-1] = residual[1]
        def solve(scale):
            obj = cls()
            for x,r in zip(values,residual):
                lib.diis.DIIS.update(obj,x,xerr=scale*r)
            saved = obj._H.copy()
            out = obj.extrapolate()
            np.testing.assert_array_equal(obj._H,saved)
            with patch.object(lib.diis.DIIS,'extrapolate',side_effect=RuntimeError):
                with self.assertRaises(RuntimeError):
                    obj.extrapolate()
            np.testing.assert_array_equal(obj._H,saved)
            return out
        np.testing.assert_allclose(solve(1.e-10),solve(1.e-4),atol=2e-12,rtol=0)

    def test_orbital_response(self):
        with lib.with_omp_threads(1):
            mol = gto.M(atom="N 0 0 0; H 0 .785 .608; H 0 -.785 .608",
                        basis="6-31g",spin=1,verbose=0)
            mf = scf.UHF(mol)
            mf.chkfile = None
            mf.kernel()
            self.assertTrue(mf.converged)
            h,split = jobs['_uhf_curvature'](mf)
            self.assertEqual(split,mol.nelec[0]*(mol.nao-mol.nelec[0]))
            _,hop,_ = newton_ah.gen_g_hop_uhf(mf,mf.mo_coeff,mf.mo_occ,with_symmetry=False)
            ref = 2*np.array([hop(x) for x in np.eye(len(h))])
            np.testing.assert_allclose(h,ref,rtol=0,atol=1.e-11)

    def test_oh_water_doublet(self):
        q=dict(method='uhf',task='freq',basis='sto-3g',cores=1,memoryMB=768,charge=0,multiplicity=2,
               atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in
                      [('O',0.,0.,0.),('H',.93,.07,0.),('H',-.24,.94,.02),
                       ('O',2.82,.08,.06),('H',3.40,.05,.78)]],
               pyscf=dict(numericalHessian=True,maxCycle=100,convTol=1.e-12,hessianSCFGradTol=1.e-8,
                          hessianPredict=True,massSets=[[0.,2.014101778,2.014101778,0.,2.014101778]]))
        with lib.with_omp_threads(1):
            r=jobs['run'](q,verbose=0)
        self.assertEqual(check(q,r),'')
        info=r['execution']['hessianSCF']['internalUHF']
        self.assertEqual((info['checked'],info['restarts']),(31,1))
        self.assertLess(info['initialCurvature'],0)
        self.assertGreater(info['minCurvature'],0)
        self.assertAlmostEqual(r['energy'],-149.3214675231374,delta=1.e-9)
        self.assertAlmostEqual(r['spinSquare'],.752666774,delta=1.e-6)
        for key,val in [('checked',30),('restarts',0),('energyLoweringHa',0.),('minCurvature',-.005)]:
            with patch.dict(info,{key:val}):
                self.assertIn('UHF',check(q,r))


if __name__ == '__main__':
    unittest.main()
