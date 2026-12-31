"""Full-dimensional water-pair coordinates and NEO-HF optimization."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
geometry = calculate.__globals__['_engine']('neo_geometry.py')
positions = [('O', (0.,0.,0.)), ('H', (.99,.02,0.)), ('H', (-.24,.97,0.)),
             ('O', (2.76,.015,.01)), ('H', (3.18,-.435,.78)), ('H', (3.18,-.435,-.76))]


class WaterPair(unittest.TestCase):
    def setUp(self):
        ctx = patch.dict(os.environ,AETHER_JOINT_NEO='1',AETHER_NEO_JOINT_GEOMETRY='1',
                         AETHER_NEO_OPT_PATH='auto',AETHER_NEO_WATER_PAIR='auto',
                         AETHER_OPT_METRIC='auto')
        ctx.start()
        self.addCleanup(ctx.stop)
        lib.num_threads(1)

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
    def test_multisite_cold_endpoint(self):
        job = dict(kind='NEO-HF',charge=0,basis='sto-3g',cores=1,memoryMB=768,
                   atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in positions],
                   nuclei=[dict(atom=i,isotope=t) for i,t in ((5,'H'),(2,'D'),(3,'H'))])
        r = calculate(dict(job,steps=45,neoOptimize=True),advanced=True)
        info = r['neoGeometry']
        self.assertTrue(info['clampedPath']['pairBend'])
        self.assertEqual(info['clampedPath']['metric'],'water-pair')
        self.assertGreater(info['clampedPath']['projected'],0)
        self.assertEqual(info['evaluations'],len(info['frames'])+info['rejectedEvaluations'])
        self.assertLessEqual(r['maxGradientHaBohr'],3.e-5)
        self.assertEqual(r['trace'][-1]['stage'],'full-verification')
        other = calculate(dict(job,atoms=r['atoms'],gradient=True),advanced=True)
        self.assertLess(abs(other['energyHa']-r['energyHa']),1.e-10)
        np.testing.assert_allclose(r['gradientHaBohr'],other['gradientHaBohr'],rtol=0,atol=1.e-8)
        for a,b in zip(r['nuclei'],other['nuclei'],strict=True):
            self.assertEqual(a['isotope'],b['isotope'])
            np.testing.assert_allclose(a['densityAO'],b['densityAO'],rtol=0,atol=1.e-8)

    def test_topology_and_rotation_derivatives(self):
        # Deliberately interleave fragments, put the quantum donor last.
        mol = gto.M(atom=[positions[i] for i in [3,2,0,4,5,1]],basis='sto-3g',verbose=0)
        find = geometry['_water_pair']
        q = dict(nuclei=[dict(atom=6,isotope='D')])
        groups = find(mol,q)
        self.assertEqual(groups,[(0,3,4),(2,1,5)])
        other = gto.M(atom=[positions[i] for i in [3,2,0,4,5,1]],basis='6-31g',verbose=0)
        self.assertEqual(find(other,dict(q,basis='6-31g')),groups)
        self.assertIsNone(find(mol,dict(q,basis='cc-pvdz')))
        self.assertIsNone(find(mol,dict(q,kind='NEO-DFT')))
        for malformed in (None,{},dict(isotope='D'),dict(atom=6)):
            self.assertIsNone(find(mol,dict(nuclei=[malformed])))
        self.assertIsNone(find(mol,dict(nuclei=[dict(atom=2,isotope='H')])))
        self.assertEqual(find(mol,dict(nuclei=[dict(atom=2,isotope='H')]+q['nuclei'])),groups)
        for invalid in (1,3,6,7):
            self.assertIsNone(find(mol,dict(nuclei=q['nuclei']+[dict(atom=invalid,isotope='H')])))
        with patch.dict(os.environ,AETHER_NEO_WATER_PAIR='off'):
            self.assertIsNone(find(mol,q))
        x = mol.atom_coords()
        params, chart = geometry['_water_chart'](x,groups)
        np.testing.assert_allclose(chart(params)[0],x,rtol=0,atol=2.e-14)
        params[:,3:6] = [[.12,-.17,.38],[-.27,.11,.09]]
        _,jac = chart(params)
        self.assertEqual(np.linalg.matrix_rank(jac),18)
        for index in range(18):
            d = np.zeros_like(params)
            d.flat[index] = 1.e-6
            numeric = (chart(params+d)[0]-chart(params-d)[0]).ravel()/2.e-6
            np.testing.assert_allclose(numeric,jac[:,index],rtol=0,atol=1.e-8)

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
    def test_donor_isotopes_and_cold_gradient(self):
        for isotope in ('H','D'):
            with self.subTest(isotope=isotope):
                job = dict(kind='NEO-HF',charge=0,basis='sto-3g',cores=1,memoryMB=768,
                           atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in positions],
                           nuclei=[dict(atom=2,isotope=isotope)],steps=30,neoOptimize=True)
                r = calculate(job,advanced=True)
                info = r['neoGeometry']
                self.assertEqual(info['clampedPath']['metric'],'water-pair')
                self.assertGreater(info['clampedPath']['projected'],0)
                self.assertEqual(info['evaluations'],len(info['frames'])+info['rejectedEvaluations'])
                self.assertTrue(r['converged'])
                self.assertEqual(r['trace'][-1]['stage'],'full-verification')
                self.assertLessEqual(r['maxGradientHaBohr'],3.e-5)
                job.pop('steps')
                cold = calculate(dict(job,atoms=r['atoms'],gradient=True,neoOptimize=False),advanced=True)
                self.assertNotIn('clampedPath',cold['neoGeometry'])
                self.assertLess(abs(cold['energyHa']-r['energyHa']),1.e-10)
                np.testing.assert_allclose(r['gradientHaBohr'],cold['gradientHaBohr'],atol=1.e-8,rtol=0)
                self.assertEqual(cold['nuclei'][0]['isotope'],isotope)
                np.testing.assert_allclose(r['nuclei'][0]['densityAO'],cold['nuclei'][0]['densityAO'],
                                           rtol=0,atol=1.e-8)


if __name__ == '__main__':
    unittest.main()
