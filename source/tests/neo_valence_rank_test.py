"""Rank and rigid-motion checks for clamped-space molecular NEO optimization."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
metric = calculate.__globals__['_engine']('neo_geometry.py')['_small_valence']

nf = 'N .02 .01 -.01; H .85 -.45 -.30; H -.824 -.475 -.33; F -.02 1.31 -.44'
cf = 'C .01 0 .02; H .893 .01 -.63; H -.913 -.02 -.59; F 0 1.08 .79; F .015 -1.13 .765'
cc = 'C -.66 0 0; H -1.22 .91 0; H -1.2 -.92 -.02; C .668 .01 0; H 1.19 .92 .03; H 1.23 -.95 .01'


def mol(atoms):
    return gto.M(atom=atoms, basis='sto-3g', verbose=0)


class ValenceRank(unittest.TestCase):
    def test_covariance_and_positive_definiteness(self):
        rotation = np.array([[.6, -.8, 0.], [.8, .6, 0.], [0., 0., 1.]])
        for atoms in (nf, cf, cc):
            m = mol(atoms)
            h = metric(m)
            self.assertIsNotNone(h)
            self.assertGreater(np.linalg.eigvalsh(h).min(), 0.)
            np.testing.assert_array_equal(h, h.T)
            xyz = m.atom_coords(unit='Angstrom') @ rotation.T + [1., -.23, 2.4]
            order = np.arange(m.natm)[::-1]
            new = mol([(m.atom_symbol(i), xyz[i]) for i in order])
            t = np.kron(np.eye(m.natm)[order], rotation)
            np.testing.assert_allclose(metric(new), t @ h @ t.T, rtol=0, atol=2.e-12)
            translation = np.tile(np.eye(3), (m.natm, 1))
            np.testing.assert_allclose(h @ translation, translation, rtol=0, atol=1.e-13)

    def test_planar_soft_modes(self):
        flat = mol(cc)
        x = flat.atom_coords()
        x[:, 2] = 0.
        h = metric(flat.set_geom_(x, unit='Bohr', inplace=False))
        # The z block has three rigid motions and three independent bends/twists.
        np.testing.assert_allclose(np.linalg.eigvalsh(h[2::3, 2::3]), [1,1,1,7,7,7],
                                   rtol=0, atol=1.e-12)

    def test_no_singular_or_wrong_connectivity(self):
        for atoms in (nf.replace('1.31', '3.4'), cf.replace('1.08', '2.8'),
                      'N 0 0 0; H .82 -.5 0; H -.82 -.5 0; F 0 1.35 0',
                      cc.replace('1.19 .92 .03', '1.19 .36 .86').replace('1.23 -.95 .01', '1.23 -.38 -.86')):
            self.assertIsNone(metric(mol(atoms)))

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'), 'joint HF unavailable')
    @patch.dict(os.environ, AETHER_NEO_OPT_PATH='auto', AETHER_OPT_METRIC='auto',
                AETHER_JOINT_NEO='1', AETHER_NEO_JOINT_GEOMETRY='1')
    def test_h_d_projection_and_fresh_endpoint(self):
        fields = [s.split() for s in nf.split(';')]
        atoms = [dict(el=el, x=float(x), y=float(y), z=float(z)) for el,x,y,z in fields]
        common = dict(kind='NEO-HF', basis='sto-3g', cores=1,
                      nuclei=[dict(atom=2,isotope='H'), dict(atom=3,isotope='D')])
        with lib.with_omp_threads(1):
            r = calculate(dict(common, atoms=atoms, neoOptimize=True), advanced=True)
            cold = calculate(dict(common, atoms=r['atoms'], gradient=True), advanced=True)
        info = r['neoGeometry']
        self.assertEqual(info['clampedPath']['metric'], 'valence')
        self.assertGreater(info['clampedPath']['projected'], 0)
        self.assertEqual(info['evaluations'], len(info['frames']) + info['rejectedEvaluations'])
        self.assertEqual(r['trace'][-1]['stage'], 'full-verification')
        self.assertLessEqual(r['maxGradientHaBohr'], info['toleranceHaBohr'])
        self.assertLess(abs(r['energyHa'] - cold['energyHa']), 1.e-10)
        np.testing.assert_allclose(r['gradientHaBohr'], cold['gradientHaBohr'], atol=1.e-8, rtol=0)
        for a,b in zip(r['nuclei'], cold['nuclei']):
            self.assertEqual(a['isotope'], b['isotope'])
            np.testing.assert_allclose(a['centroidA'], b['centroidA'], atol=1.e-8, rtol=0)


if __name__ == '__main__':
    unittest.main()
