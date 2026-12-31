"""Single-site k meshes retain the dense reference on the same grid."""
from pathlib import Path
import os
import runpy
import unittest
import numpy as np

neo=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/periodic_neo.py'))


def input_cell():
    return dict(kind='periodicNEO',cores=1,sites=[2],toleranceHa=1.e-9,
        bands=dict(atoms=[dict(el='Li',x=.01,y=.01,z=0.),dict(el='H',x=2.11,y=.05,z=-.02)],
                   mesh=[1,3,1],cell=[[.03,2.02,2.03],[2.04,-.002,2.06],[2.04,2.06,-.012]],
                   basis='gth-szv',precision=1.e-5),
        aoMode='reciprocal',fftMesh=[55]*3,memoryMB=1024,kineticLattice='overlap')


@unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Periodic solver')
class SingleRadialTest(unittest.TestCase):
    def test_energy_and_isotope_seed(self):
        q=input_cell()
        ref=neo['calculate'](dict(q,radialMode='dense'))
        new=neo['calculate'](q)
        self.assertNotIn('radialField',ref)
        self.assertTrue(new['converged'])
        self.assertEqual(new['radialField']['mode'],'stream')
        self.assertLess(new['radialField']['tableBytes'],new['radialField']['denseBytesAvoided'])
        self.assertGreater(new['acceleration']['jointInverseSteps'],0)
        self.assertEqual(new['acceleration']['isotopeSeedHits'],1)
        self.assertEqual(ref['clamped'],new['clamped'])
        for s in ('H','D'):
            self.assertFalse(new[s]['metallic'])
            self.assertAlmostEqual(new[s]['electrons'],ref[s]['electrons'],delta=1e-10)
            self.assertAlmostEqual(new[s]['energyHa'],ref[s]['energyHa'],delta=1e-11)
            self.assertAlmostEqual(new[s]['gapEV'],ref[s]['gapEV'],delta=1e-8)
            for p,r in zip(new[s]['points'],ref[s]['points']):
                np.testing.assert_allclose(p['energiesEV'],r['energiesEV'],rtol=0,atol=1e-8)
            self.assertAlmostEqual(new[s]['sites'][0]['normalization'],1.,delta=1e-10)
        self.assertAlmostEqual(new['deltaGapMeV'],ref['deltaGapMeV'],delta=1e-6)

    def test_fallbacks(self):
        for options in [dict(toleranceHa=1.e-11),dict(gammaKernel='reference'),
                        dict(exponents=[8,16,32,64])]:
            with self.subTest(**options):
                result=neo['calculate'](dict(input_cell(),**options))
                self.assertTrue(result['converged'])
                self.assertNotIn('radialField',result)
                self.assertEqual(result['acceleration']['jointInverseSteps'],0)
