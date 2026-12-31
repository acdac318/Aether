"""Exercise the real JSON bridge and independent displaced ground-state energies."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'

import numpy as np
from pyscf.lib import param

compute = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'theory.py'))['calculate']
H2 = dict(kind='NEO-HF',atoms=[dict(el='H',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=.85)],
          nuclei=[dict(atom=2,isotope='H')])
HDO = dict(kind='NEO-HF',
           atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=.04,y=.768,z=.586),
                  dict(el='H',x=-.02,y=-.77,z=.592)],
           nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')])


def solve(spec,**kwargs):
    return compute(copy.deepcopy(dict(spec,**kwargs)),advanced=True)


def difference(spec,direction,h=.00015):
    """Different route from neo_geometry. Submit single points with input in Å."""
    def at(offset):
        s = copy.deepcopy(spec)
        for a,move in zip(s['atoms'],direction):
            for axis,component in zip('xyz',move):
                a[axis] += float(component*offset*param.BOHR)
        return solve(s)['energyHa']
    return (at(h)-at(-h))/(2*h)


class Geometry(unittest.TestCase):
    def test_joint_gradient_and_cold_restart(self):
        from pyscf import scf
        if not hasattr(scf.hf.RHF,'check_linear_dependency'):
            self.skipTest('PySCF does not provide the joint seed metric')
        engine=compute.__globals__['_engine']('neo_geometry.py')
        scope=engine['neo']['mean_field'].__globals__
        with patch.dict(os.environ,AETHER_JOINT_NEO='1',AETHER_PACKED_MIXED='1',
                        AETHER_NEO_JOINT_GEOMETRY='0'):
            reference=solve(HDO,gradient=True)
            os.environ['AETHER_NEO_JOINT_GEOMETRY']='1'
            result=solve(HDO,gradient=True)
            self.assertEqual([t['stage'] for t in result['trace']],
                             ['joint-predictor','full-verification'])
            final=result['trace'][-1]
            self.assertTrue(final['packedMixed'])
            for key in ('electronicGradient','nuclearResidual','deltaDensity'):
                self.assertLess(final[key],1e-8)
            self.assertAlmostEqual(result['energyHa'],reference['energyHa'],delta=2e-11)
            np.testing.assert_allclose(result['gradientHaBohr'],reference['gradientHaBohr'],
                                       atol=1e-8,rtol=0)
            with patch.dict(scope,_joint_seed=lambda *a,**kw:None):
                self.assertEqual(solve(HDO,gradient=True),reference)
            with patch.dict(scope,_joint_seed=lambda *a,**kw:self.fail('unexpected predictor')):
                damped=solve(H2,gradient=True,nuclearMixer='damped')
                self.assertTrue(damped['converged'])
                self.assertNotIn('packedMixed',damped['trace'][-1])

    def analytic(self,spec,directions,tolerance):
        out = solve(spec,gradient=True)
        json.dumps(out,allow_nan=False)
        self.assertEqual(out['gradientType'],'analytic')
        self.assertEqual(out['neoGeometry']['evaluations'],1)
        self.assertFalse(out['neoOptimized'])
        self.assertIsNone(out['neoGeometry']['stepBohr'])
        deriv = np.array(out['gradientHaBohr'])
        np.testing.assert_allclose(sum(map(np.asarray,out['gradientTermsHaBohr'].values())),deriv,atol=1e-12)
        np.testing.assert_allclose(deriv.sum(axis=0),0,atol=1e-8)
        for direction in directions:
            self.assertAlmostEqual(float(np.sum(direction*deriv)),difference(spec,direction),delta=tolerance)
        return out

    def test_hdo_all_components(self):
        out = self.analytic(HDO,np.eye(9).reshape(9,3,3),2e-7)
        self.assertGreater(np.linalg.norm(out['gradientTermsHaBohr']['quantumRepulsion']),.01)
        xyz = np.array([[a[c] for c in 'xyz'] for a in HDO['atoms']])
        torque = np.cross(xyz,out['gradientHaBohr']).sum(axis=0)
        self.assertLess(np.linalg.norm(torque),1e-7)

    def test_hf_split_valence_quantum_and_classical_h(self):
        s = dict(H2,basis='6-31g**')
        self.analytic(s,[np.eye(6)[5].reshape(2,3)],2e-7)

    def test_dft_moving_grid(self):
        for isotope,epc in [('H','epc17-2'),('D','mass-epc17-2')]:
            with self.subTest(isotope=isotope):
                s = dict(H2,kind='NEO-DFT',method='pbe0',epc=epc,nuclei=[dict(atom=2,isotope=isotope)])
                out = self.analytic(s,[np.eye(6)[5].reshape(2,3)],2e-6)
                self.assertGreater(np.linalg.norm(out['gradientTermsHaBohr']['epc']),1e-4)

    def test_optimize_actual_neo_surface(self):
        r = solve(H2,neoOptimize=True)
        path = r['neoGeometry']
        self.assertTrue(r['neoOptimized'])
        self.assertFalse(path['clampedPreoptimized'])
        self.assertGreater(path['acceptedSteps'],0)
        self.assertEqual(path['acceptedSteps'],len(path['frames'])-1)
        self.assertEqual(path['frames'][-1]['atoms'],r['atoms'])
        self.assertLess(r['maxGradientHaBohr'],path['toleranceHaBohr'])
        self.assertTrue(np.all(np.diff([f['energyHa'] for f in path['frames']])<0))
        self.assertAlmostEqual(r['energyHa'],solve(H2,atoms=r['atoms'])['energyHa'],delta=1e-9)
        self.assertLess(abs(difference(dict(H2,atoms=r['atoms']),np.eye(6)[5].reshape(2,3))),3.1e-5)

    def test_numerical_mp2(self):
        s = dict(H2,kind='NEO-MP2')
        r = solve(s,gradient=True)
        self.assertEqual(r['gradientType'],'central-difference')
        self.assertNotIn('gradientTermsHaBohr',r)
        self.assertEqual(r['neoGeometry']['evaluations'],3)
        self.assertEqual(r['neoGeometry']['displacedEvaluations'],2)
        self.assertEqual(r['neoGeometry']['rejectedEvaluations'],0)
        check=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/study_checks.py'))['rejection']
        self.assertEqual(check(dict(s,gradient=True),r),'')
        bad=copy.deepcopy(r)
        bad['neoGeometry']['displacedEvaluations']+=2
        self.assertIn('evaluation counts',check(dict(s,gradient=True),bad))
        self.assertIn('gradient tolerance',check(dict(s,neoOptimize=True),dict(r,neoOptimized=True)))
        full=solve(s,gradient=True,gradientSymmetry=False)
        self.assertEqual(full['neoGeometry']['evaluations'],13)
        np.testing.assert_allclose(r['gradientHaBohr'],full['gradientHaBohr'],atol=2e-8,rtol=0)
        self.assertAlmostEqual(r['gradientHaBohr'][1][2],difference(s,np.eye(6)[5].reshape(2,3)),delta=5e-7)

    def test_two_centre_translation(self):
        # No Cartesian mirror plane, no exchange of isotope labels.
        atoms=[dict(el='Li',x=.13,y=-.38,z=.2),dict(el='H',x=.63,y=.22,z=1.6)]
        s = dict(H2,kind='NEO-MP2',atoms=atoms,nuclei=[dict(atom=2,isotope='D')])
        reduced = solve(s,gradient=True)
        full = solve(s,gradient=True,gradientSymmetry=False)
        self.assertEqual(reduced['neoGeometry']['evaluations'],7)
        self.assertEqual(full['neoGeometry']['evaluations'],13)
        self.assertEqual(reduced['differencePlan']['displacedCalculations'],6)
        self.assertEqual(reduced['energyHa'],full['energyHa'])
        np.testing.assert_allclose(reduced['gradientHaBohr'],full['gradientHaBohr'],atol=2.e-8,rtol=0)
        np.testing.assert_allclose(np.sum(full['gradientHaBohr'],axis=0),0,atol=2.e-8,rtol=0)

    def test_two_centre_exclusions(self):
        from pyscf import gto
        engine=compute.__globals__['_engine']('neo_geometry.py')
        plan=engine['_difference_plan']
        m=gto.M(atom='H 0 0 0; H 0 0 .85',basis='sto-3g',verbose=0)
        for spec in (dict(H2,kind='NEO-CASCI'),dict(H2,kind='NEO-CCSD',ccVirtuals=2),
                     dict(H2,kind='NEO-FCI',gradientSymmetry=False)):
            self.assertEqual(len(plan(m,spec,{},{})),6)
        spec=dict(H2,kind='NEO-MP2')
        state=dict(de=np.eye(m.nao))
        with patch.dict(plan.__globals__,_reflected_density=lambda *args:False):
            self.assertEqual(len(plan(m,spec,dict(nuclei=[]),state)),6)
        # A translation of a triatomic cannot identify two single-site moves.
        tri=gto.M(atom='O 0 0 0; H .26 .38 .85; H -.44 .74 -.11',basis='sto-3g',verbose=0)
        self.assertEqual(len(plan(tri,spec,dict(nuclei=[]),dict(de=np.eye(tri.nao)))),9)

    def test_refuse_invalid_or_unconverged(self):
        with self.assertRaisesRegex(ValueError,'did not converge'):
            solve(H2,neoOptimize=True,steps=1)
        with self.assertRaises(ValueError):
            solve(H2,kind='NEO-TDDFT',gradient=True)
        with self.assertRaises(ValueError):
            solve(H2,gradient=True,optimizeNuclearBasis=True)
        with self.assertRaises(ValueError):
            solve(H2,gradient=True,steps=3)


if __name__=='__main__':
    unittest.main(verbosity=2)
