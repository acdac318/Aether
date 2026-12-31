"""The local molecular grid builder must reproduce every aligned PySCF row."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, dft, gto, lib
from pyscf.dft import gen_grid

scf = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/aether_scf.py'))


@unittest.skipUnless(__version__ == '2.15.1' and sys.platform == 'win32', 'Qualified molecular grid version')
class GridOrder(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, AETHER_GRID_ORDER='auto')
        env.start()
        self.addCleanup(env.stop)
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)

    def test_permutation_boundaries_and_duplicates(self):
        mol = gto.M(atom='H 0 0 0; H .3 -.5 .8', basis='sto-3g', verbose=0)
        xyz = mol.atom_coords()
        low, high = xyz.min(0)-4.2, xyz.max(0)+4.2
        widths = (high-low)/np.rint((high-low)*(1./1.2))
        faces = low + np.arange(-2,12)[:,None]*widths
        pts = np.vstack((faces, faces[::-1], np.nextafter(faces, np.inf),
                         np.nextafter(faces, -np.inf), [[-100.,0.,0.],[0.,0.,100.]]))
        np.testing.assert_array_equal(scf['_box_order'](mol, pts), gen_grid.arg_group_grids(mol, pts))

    def test_tables_and_masks(self):
        for atoms in ('Li .1 .2 .3; H .08 -.82 1.44', 'F .01 .02 -.05; H -.1 .8 .6',
                      'N -.001 .01 .2; N 0 .1 1.34'):
            mol = gto.M(atom=atoms, basis='3-21g', verbose=0, max_memory=512)
            for level in (0,1,2,3):
                mf = dft.RKS(mol, xc='pbe0')
                expected = gen_grid.Grids(mol)
                actual = mf.grids
                actual.level = expected.level = level
                expected.build(with_non0tab=True)
                self.assertTrue(scf['_ordered_grid'](mf))
                self.assertIs(mf.grids, actual)
                self.assertIs(actual.non0tab, actual.screen_index)
                for key in ('coords','weights','atm_idx','quadrature_weights','non0tab','screen_index'):
                    a,b = getattr(actual,key),getattr(expected,key)
                    self.assertEqual(a.dtype,b.dtype)
                    self.assertEqual(a.shape,b.shape)
                    self.assertEqual(a.tobytes(), b.tobytes(), (level,atoms,key))
                self.assertFalse(scf['_ordered_grid'](mf))

    def test_scope(self):
        mol = gto.M(atom='Li 0 0 0; H 0 0 1.64', basis='sto-3g', verbose=0, max_memory=512)
        mf = dft.RKS(mol, xc='pbe0')
        water = gto.M(atom='O 0 0 0; H 0 .78 .6; H .01 -.78 .6', basis='sto-3g', verbose=0)
        self.assertFalse(scf['_ordered_grid'](dft.RKS(water)))
        self.assertFalse(scf['_ordered_grid'](dft.UKS(mol)))
        for obj, name, value in [(mf, 'small_rho_cutoff', 1.e-10), (mf, 'max_memory', 40),
                                 (mf.grids,'level',5), (mf.grids,'atom_grid',(20,50))]:
            with patch.object(obj,name,value):
                self.assertFalse(scf['_ordered_grid'](mf))
                self.assertIsNone(mf.grids.coords)
        with patch.dict(os.environ, AETHER_GRID_ORDER='off'):
            self.assertFalse(scf['_ordered_grid'](mf))
            self.assertIsNone(mf.grids.weights)
