"""Small-cell H/D field reuse. No approximations or external data."""
import copy
import os
import runpy
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/periodic_neo.py'))['calculate']


def sample():
    points = [(.21,.28,.22),(.21,.28,1.14),(1.64,1.75,1.76),(1.66,1.75,2.53)]
    bands = dict(atoms=[dict(el='H',x=x,y=y,z=z) for x,y,z in points],
                 cell=(np.eye(3)*3.08).tolist(),mesh=[1,1,1],
                 basis='gth-szv',precision=1.e-4)
    return dict(kind='periodicNEO',bands=bands,sites=[1,2,3,4],
                exponents=[2,4,8,16,32,64,128],fftMesh=[49]*3,
                cores=1,memoryMB=1536,toleranceHa=1.e-9,maxCycles=80,
                maxSeconds=180,aoMode='reciprocal')


class SmallGammaStream(unittest.TestCase):
    def test_joint_map_and_seed(self):
        job = sample()
        with patch.dict(os.environ,AETHER_SMALL_STREAM='off'):
            reference = calculate(copy.deepcopy(job))
        self.assertFalse(reference['acceleration']['smallGammaStream'])
        self.assertEqual(reference['acceleration']['isotopeSeedHits'],0)
        for mode in ('reciprocal','auto'):
            with self.subTest(mode=mode), patch.dict(os.environ,AETHER_SMALL_STREAM='auto',
                                                     AETHER_GAMMA_RFFT='auto'):
                fast = calculate(copy.deepcopy(dict(job,aoMode=mode)))
                a = fast['acceleration']
                self.assertTrue(a['smallGammaStream'])
                self.assertEqual(a['isotopeSeedHits'],1)
                self.assertEqual(a['jointInverseSteps'],sum(len(fast[i]['trace'])-1 for i in ('H','D')))
                self.assertTrue(fast['converged'] and reference['converged'])
                self.assertEqual(fast['fftMesh'],job['fftMesh'])
                for state in ('clamped','H','D'):
                    l,r = reference[state],fast[state]
                    self.assertLess(abs(l['energyHa']-r['energyHa']),1.e-10)
                    self.assertLess(abs(l['electrons']-r['electrons']),1.e-9)
                    self.assertEqual(len(l['trace']),len(r['trace']))
                    self.assertLess(r['nuclearResidualHa'],1.e-8)
                    np.testing.assert_allclose(l['points'][0]['energiesEV'],r['points'][0]['energiesEV'],
                                               rtol=0,atol=1.e-8)
                    for u,v in zip(l['sites'],r['sites'],strict=True):
                        self.assertAlmostEqual(u['rmsA'],v['rmsA'],delta=1.e-10)
                        self.assertAlmostEqual(v['normalization'],1.,delta=1.e-8)
        # Breaking the paired-vector check forces the original complex path.
        with patch.dict(calculate.__globals__,_gamma_real_plan=lambda *args:None):
            restored = calculate(copy.deepcopy(job))
        self.assertFalse(restored['acceleration']['smallGammaStream'])
        for state in ('clamped','H','D'):
            self.assertEqual(reference[state],restored[state])


if __name__=='__main__':
    unittest.main()
