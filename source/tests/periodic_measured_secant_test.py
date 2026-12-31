"""Fixed-cell BFGS secant tests on a synthetic anisotropic two-site well."""
from pathlib import Path
from unittest.mock import patch
import unittest
import os
import runpy
import numpy as np
import scipy


core = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'periodic_gradient.py'))
inverse = core['_measured_inverse']


class SecantTest(unittest.TestCase):
    def test_positive_secant_and_all_directions(self):
        s = np.array([.026, -.014, .011])
        y = np.array([.001, -.0005, .0001])
        for x,g in [(s,y),(np.r_[s,-s],np.r_[y,-y]),(np.r_[-s,s],np.r_[-y,y])]:
            scale,h = inverse(x,g)
            self.assertGreater(scale,1.)
            np.testing.assert_allclose(h@g,x,atol=1.e-15,rtol=0)
            self.assertGreater(np.linalg.eigvalsh(h).min(),0.)
            np.testing.assert_array_equal(h,h.T)
            if x.size==6:
                np.testing.assert_allclose(h@np.r_[s,s],np.r_[s,s],atol=1.e-15,rtol=0)

    def test_unsuitable_secant(self):
        s = np.array([.03,.0,.0])
        y = .04*s
        for a,b in [(s,-y),(s,np.zeros(3)),(s,y[::-1]),(s,np.full(3,np.nan)),
                    (s,s*2),(s,.001*s),(np.r_[s,s],np.r_[y,-y]),(np.r_[s,-s],np.r_[y,y])]:
            self.assertIsNone(inverse(a,b))

    def series(self, mobile, *, mode=None, metallic=False, levels=(.031,.042,.055), switch='on'):
        atoms = [dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=3.08,y=.051,z=-.052)]
        b = dict(atoms=atoms,cell=(4.*(1.-np.eye(3))).tolist(),mesh=[1,3,1],basis='gth-szv',pseudo='gth-pade')
        opt = dict(isotope='D',atoms=mobile,tolerance=1.e-6,maxSteps=25)
        if mode is not None:
            opt['initialMetric']=mode
        p = dict(bands=b,optimization=opt,device='cpu',angular=None,epc='none',symmetry='time-reversal',
                 sites=[2],cores=1,aoMode='auto',kineticLattice='overlap',toleranceHa=1.e-9,
                 fftMesh=[55]*3,gammaKernel='auto',radialMode='auto',electronicSolver='full')
        calls = []
        def solve(q,cell,start):
            points = cell['atoms']
            self.assertIsNone(q['optimization'])
            self.assertEqual(q['bands']['atoms'],points)
            coords = np.array([[a[k] for k in 'xyz'] for a in points])
            calls.append(coords)
            u = coords[1]-coords[0]-[3.,0.,0.]
            g = u*np.array(levels)
            state = dict(gradientHaBohr=[(-g).tolist(),g.tolist()],gradientType='analytic',
                         metallic=metallic,energyHa=float(.5*g@u),trace=[{},{}],translationResidualHaBohr=0.)
            return dict(H=state,D=state,clamped=state,mesh=cell['mesh'],converged=True,
                        aoEvaluation='reciprocal',fftMesh=[55]*3,warnings=[])
        with patch.dict(os.environ,AETHER_NEO_SECANT=switch):
            r = core['optimize'](p,b,solve,1.)
        g = r['geometry']
        self.assertTrue(g['converged'])
        self.assertLessEqual(g['steps'],opt['maxSteps'])
        self.assertEqual(g['geometrySolves'],len(calls))
        self.assertEqual(len(g['evaluations']),len(calls))
        self.assertEqual(g['steps']+1+g['rejectedTrials'],len(calls))
        self.assertEqual(g['scfCycles']['D'],2*len(calls))
        self.assertEqual(g['evaluations'][-1]['energyHa'],r['D']['energyHa'])
        if len(mobile)==1:
            np.testing.assert_array_equal(calls[0][0],calls[-1][0])
        return g,calls

    @unittest.skipUnless(np.lib.NumpyVersion(scipy.__version__)>='1.12.0','BFGS initial inverse')
    def test_restart_and_opt_out(self):
        for mobile in ([2],[2,1],[1,2]):
            a,x = self.series(mobile)
            b,y = self.series(mobile,switch='off')
            self.assertIn('measuredInverseScale',a)
            self.assertNotIn('measuredInverseScale',b)
            np.testing.assert_array_equal(x[:3],y[:3])
        for opts in (dict(mode='identity'),dict(metallic=True)):
            g,pts = self.series([2],**opts)
            self.assertNotIn('measuredInverseScale',g)
        g,pts = self.series([2],levels=(.1,.1,.1))
        self.assertTrue(g['converged'])
