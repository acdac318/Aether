
from pathlib import Path
import sys, unittest
from unittest.mock import patch
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'python/src'),str(root/'tests')]
from pyscf.grad import tdrhf
from pyscf.scf import cphf
from aether_research import excited_path as ep
from projected_audit_test import reference

class Response(unittest.TestCase):
    def test_derivatives(self):
        m,mf=reference('3-21g')
        d=np.array([[[0.,0.,0.],[.2,.1,0.],[0.,0.,0.]],[[0.,0.,0.],[0.,0.,0.],[-.1,.3,.05]]])
        old=(cphf.solve,tdrhf.grad_elec,tdrhf.Gradients.grad_elec,tdrhf.Gradients.extra_force)
        trial=ep.verify_projected_spectrum(m,mf,3,d,atol_ha=1.e-8)
        self.assertTrue(trial['verified'])
        self.assertTrue(all(x['usedPredictor'] and x['scfCycles']>0 for x in trial['points']))
        self.assertLess(max(r['orbitalGradient'] for r in trial['points']),1.e-9)
        r=trial['analytic']['response']
        self.assertEqual(r['solver'],'CIS integral reuse')
        self.assertLess(r['preconditionedResidual'],1.e-12)
        self.assertLess(r['zDifference'],1.e-12)
        other=ep.projected_spectrum(m,mf,3,d,response_check=True)
        self.assertEqual(other['response']['solver'],'batched AO response')
        np.testing.assert_allclose(other['gradientHaBohr'],trial['analytic']['gradientHaBohr'],rtol=0,atol=1.e-9)
        self.assertEqual(old,(cphf.solve,tdrhf.grad_elec,tdrhf.Gradients.grad_elec,tdrhf.Gradients.extra_force))
        self.assertIs(tdrhf.grad_elec.__globals__['cphf'],cphf)
    def test_step(self):
        m,mf=reference('3-21g')
        out=ep.calculate(m,mf,dict(method='rhf',roots=3,root=1,track=True,steps=2))
        self.assertEqual(len(out['trajectory']),3)
        self.assertTrue(all(row['response']['passed'] for row in out['trajectory']))
        self.assertLess(out['trajectory'][-1]['energyHa'],out['trajectory'][0]['energyHa'])
    def test_large_audited(self):
        m,mf=reference('6-31g*')
        d=np.zeros((3,3));d[1,0]=1.
        a=ep.projected_spectrum(m,mf,3,d,response_check=True)
        b=ep.projected_spectrum(m,mf,3,d,response_check=True,solver='direct')
        self.assertEqual(a['response']['solver'],'Krylov')
        self.assertTrue(a['response']['passed'])
        self.assertTrue(b['response']['passed'])
        np.testing.assert_allclose(a['gradientHaBohr'],b['gradientHaBohr'],atol=1.e-7,rtol=0)
    def test_refine(self):
        m,mf=reference('3-21g')
        d=np.zeros((3,3));d[1,0]=1.
        # Exercise a failed first iterate without changing any PySCF settings.
        with patch.object(ep,'_batch_fits',return_value=False):
            a=ep.projected_spectrum(m,mf,3,d,response_check=True)
        r=a['response']
        self.assertTrue(r['passed'])
        self.assertLess(r['zDifference'],2.e-8)
        if r['initialResidual']>r['tolerance']:
            self.assertGreater(r['refinements'],0)
            self.assertLess(r['preconditionedResidual'],1.e-12)
    def test_fallback(self):
        m,mf=reference('sto-3g')
        seed=mf.make_rdm1()
        dm,it=ep._trial_density(mf,mf,None,seed)
        np.testing.assert_equal(dm,seed)
        self.assertEqual(it,0)
        self.assertFalse(np.shares_memory(dm,seed))
        td,_=ep.spectrum(m,mf,3)
        grad=td.nuc_grad_method()
        grad.grad_elec=lambda:None
        self.assertFalse(ep._install_response(grad,{}))
if __name__=='__main__':
    unittest.main()
