"""End-to-end checks for an explicit orbital residual target on numerical Hessians."""
import os
from contextlib import ExitStack
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, scf

root=Path(__file__).resolve().parents[1]
jobs=runpy.run_path(str(root/'bridge/jobs.py'))
check=runpy.run_path(str(root/'bridge/study_checks.py'))['_molecular_result']


def water(**kw):
    q=dict(method='rhf',task='freq',basis='sto-3g',cores=1,memoryMB=768,charge=0,multiplicity=1,
           atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in
                  [('O',0.,0.,0.),('H',.93,.07,0.),('H',-.24,.94,.02)]])
    q['pyscf']=dict(dict(numericalHessian=True,convTol=1e-12,hessianSCFGradTol=1e-8,
                         hessianPredict=True,massSets=[[0.,2.014101778,2.014101778]]),**kw)
    return q


class Stationarity(unittest.TestCase):
    def setUp(self):
        stack=ExitStack()
        self.addCleanup(stack.close)
        stack.enter_context(lib.with_omp_threads(1))
        stack.enter_context(patch.dict(os.environ,AETHER_DISPLACEMENT_SYMMETRY='on'))

    def test_final_orbital_residual_and_replay(self):
        q=water()
        original=scf.hf.RHF.post_kernel
        seen=[]
        def record(mf,env):
            # Independently form the unshifted physical Fock at the final density.
            f=mf.get_fock(dm=env["dm"])
            seen.append(float(np.linalg.norm(mf.get_grad(env["mo_coeff"],env["mo_occ"],f))))
            return original(mf,env)
        with patch.object(scf.hf.RHF,"post_kernel",record):
            current=jobs['run'](q,verbose=0)
        self.assertEqual(check(q,current),'')
        strict=current['execution']['hessianSCF']
        self.assertEqual(len(seen),19)
        self.assertEqual(strict['verifiedSolves'],len(seen))
        self.assertEqual(strict['predicted'],9)
        self.assertEqual(strict['resets'],0)
        self.assertLess(max(seen),1e-8)
        self.assertAlmostEqual(max(seen),strict['maxOrbitalGradient'],delta=1e-12)
        no_prediction=jobs['run'](water(hessianPredict=False),verbose=0)
        self.assertEqual(current['energy'],no_prediction['energy'])
        self.assertEqual(current['orbitals'],no_prediction['orbitals'])
        ref=jobs['run'](water(numericalHessian=False,hessianPredict=False,hessianSCFGradTol=0.),verbose=0)
        for r in (current,no_prediction):
            for a,b in ((r,ref),(r['massSeries']['variants'][0],ref['massSeries']['variants'][0])):
                np.testing.assert_allclose(a['frequencies'],b['frequencies'],atol=.05,rtol=0)
        for key,value in (('verifiedSolves',18),('maxAbsDeltaHa',1e-12),('gradientTolerance',1e-7),
                          ('maxOrbitalGradient',1e-8),('maxOrbitalGradient',float('nan')),
                          ('resets',10),('predicted',True)):
            with patch.dict(strict,{key:value}):
                self.assertIn('Hessian',check(q,current))
        self.assertTrue(check(water(hessianPredict=False),current))
        del current['execution']['hessianSCF']
        self.assertTrue(check(q,current))

    def test_final_extra_iteration_cannot_accept_by_energy_alone(self):
        q=water()
        original=scf.hf.RHF.post_kernel
        checks=[]
        def verify(mf,env):
            checks.append(mf.check_convergence(dict(env,e_tot=0.,last_hf_e=0.,norm_gorb=1.01e-8)))
            checks.append(mf.check_convergence(dict(env,e_tot=0.,last_hf_e=1.01e-12,norm_gorb=0.)))
            # The predicate also records the residual. Restore the real
            # observation after both synthetic rejection probes.
            self.assertTrue(mf.check_convergence(env))
            return original(mf,env)
        with patch.object(scf.hf.RHF,'post_kernel',verify):
            jobs['run'](q,verbose=0)
        self.assertEqual(checks,[False]*38)

    def test_reset_suspect_predictions(self):
        q=water()
        pred=jobs['_opposite_density']
        checked=[]
        def discontinuous(dm,mf):
            checked.append(1)
            return pred(dm,mf) if len(checked)%2 else None
        with patch.dict(jobs['run'].__globals__,_opposite_density=discontinuous):
            r=jobs['run'](q,verbose=0)
        self.assertEqual(check(q,r),'')
        self.assertEqual(r['execution']['hessianSCF']['resets'],9)
        cold=jobs['run'](water(hessianPredict=False),verbose=0)
        np.testing.assert_allclose(r['frequencies'],cold['frequencies'],atol=1.e-7,rtol=0)

    def test_validation(self):
        for kw in (dict(hessianSCFGradTol=0),dict(hessianSCFGradTol=False),dict(hessianSCFGradTol=1e-11),
                   dict(hessianSCFGradTol=1.e-5),dict(hessianSCFGradTol=float('nan')),
                   dict(hessianPredict='yes'),dict(ri=True),dict(adaptiveSCF=True),
                   dict(numericalHessian=False),dict(aetherSCF='auto'),dict(newton=True)):
            with self.subTest(kw=kw),self.assertRaises(ValueError):
                jobs['validate'](water(**kw))
        for extra in (dict(method='pbe'),dict(task='sp'),dict(recovered=True)):
            with self.assertRaises(ValueError):
                jobs['validate'](dict(water(),**extra))


if __name__=='__main__':
    unittest.main()
