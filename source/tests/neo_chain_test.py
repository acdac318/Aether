"""Check the peroxide chart, redundant angles, disallowed paths and physical endpoints."""
import os
from pathlib import Path
import runpy
from unittest import TestCase
from unittest.mock import patch
import numpy as np
from pyscf import gto, lib

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
geo = calculate.__globals__['_engine']('neo_geometry.py')
peroxide = 'O 0 0 0;H -.23 .92 .03;H 1.70 -.32 .88;O 1.45 .03 0'
methane = 'C .02 .02 0; H .63 .62 .60; H -.61 -.67 .59; H .58 -.60 -.66; H -.67 .64 -.62'


def molecule(atoms):
    return gto.M(atom=atoms, basis='sto-3g', verbose=0)


class Hydrides(TestCase):
    def test_chain_coordinates(self):
        m = molecule(peroxide)
        x = m.atom_coords()
        ids = geo['_small_valence'](m)
        self.assertEqual(ids,(1,0,3,2))
        q,geom = geo['_peroxide_chart'](x,ids)
        np.testing.assert_allclose(geom(q)[0],x,atol=1.e-14,rtol=0)
        for angle in (q[5], 0., np.pi, np.pi+.02, -2.6):
            q[5] = angle
            xyz,jac = geom(q)
            est = np.column_stack([((geom(q+j)[0]-geom(q-j)[0])/2.e-5).ravel()
                                   for j in np.eye(6)*1.e-5])
            np.testing.assert_allclose(est,jac,atol=2e-10,rtol=0.)
            self.assertEqual(np.linalg.matrix_rank(jac),6)
            a,b,c,d = xyz[list(ids)]
            np.testing.assert_allclose([np.linalg.norm(t) for t in (c-b,a-b,d-c)],q[:3],atol=1e-13)

    def test_positive_metric_and_connectivity(self):
        for atoms in (methane, 'C 0 0 0; H .92 .59 0; H -.92 .59 0; O 0 -1.22 0',
                      'C 0 0 0;H .96 0 -.35;H -.53 .91 -.36;H -.56 -.87 -.38;F .03 .03 1.37'):
            metric = geo['_small_valence'](molecule(atoms))
            np.testing.assert_array_equal(metric,metric.T)
            self.assertGreater(np.linalg.eigvalsh(metric).min(),0.)
            trans = np.tile(np.eye(3),(len(metric)//3,1))
            np.testing.assert_allclose(metric@trans,trans,atol=2e-14,rtol=0)
        for atoms in (peroxide.replace('1.45','4.5'), 'O 0 0 0;H 0 0 1; H 0 0 -1; O 1.5 0 0',
                      'O 0 0 0; H -1 0 0; O 1.48 0 0; H 2.48 0 0'):
            self.assertIsNone(geo['_small_valence'](molecule(atoms)))

    def test_pair_relaxation(self):
        atoms = []
        for pt in peroxide.split(';'):
            el,*xyz = pt.split()
            atoms.append(dict(el=el,**dict(zip('xyz',map(float,xyz)))))
        q = dict(kind='NEO-HF',charge=0,basis='sto-3g',atoms=atoms,
                 nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')],
                 neoOptimize=True,steps=45,cores=1,memoryMB=768)
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC='auto'):
            r = calculate(q,advanced=True)
        self.assertTrue(r['converged'])
        self.assertEqual(r['neoGeometry']['clampedPath']['metric'],'chain')
        self.assertLessEqual(r['maxGradientHaBohr'],3.e-5)
        self.assertEqual(r['trace'][-1]['stage'],'full-verification')
        for i,j in zip(r['neoGeometry']['frames'],r['neoGeometry']['frames'][1:]):
            self.assertLessEqual(j['energyHa'],i['energyHa'])
