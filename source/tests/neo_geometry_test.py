"""Exercise the real JSON bridge and independent displaced ground-state energies."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest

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
        self.assertEqual(r['neoGeometry']['evaluations'],5)
        full=solve(s,gradient=True,gradientSymmetry=False)
        self.assertEqual(full['neoGeometry']['evaluations'],13)
        np.testing.assert_allclose(r['gradientHaBohr'],full['gradientHaBohr'],atol=2e-8,rtol=0)
        self.assertAlmostEqual(r['gradientHaBohr'][1][2],difference(s,np.eye(6)[5].reshape(2,3)),delta=5e-7)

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
