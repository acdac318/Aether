"""Full integer image enumeration and numerical Gamma NEO regression."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib
from pyscf.pbc import gto

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root / "bridge/periodic_neo.py"))
bloch = neo["bloch"]
fold = bloch["gamma_half_grid"]


class FoldImages(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cell = gto.Cell(a=[[3.25, 0, 0], [.15, 3.34, 0], [-.02, .11, 3.33]],
                            atom="O 1.27 1.34 1.16; H 1.93 1.31 1.84; H .45 1.35 1.64",
                            basis="gth-szv", pseudo="gth-pade", precision=1.e-4, verbose=0).build()
        cls.k = np.zeros((1, 3))

    def test_aliases_and_memory_limit(self):
        for grid in ((13, 15, 17), (55, 57, 59), (17, 13, 1)):
            with self.subTest(grid=grid):
                full = bloch["reciprocal_grid"](self.cell, self.k, grid, 1536)
                limit = len(full[0])
                self.assertIsNone(fold(self.cell, self.k, grid, 1536, limit-1))
                selection = fold(self.cell, self.k, grid, 1536, limit)
                self.assertIsNotNone(selection)
                expected = neo["_gamma_half_vectors"](grid, full)
                for a, b in zip(selection, expected):
                    np.testing.assert_array_equal(a, b)
                    self.assertEqual(a.dtype, b.dtype)
                self.assertLess(selection[1].max(), grid[0]*grid[1]*(grid[2]//2+1))

    def test_invalid_inputs_fall_back(self):
        for k, grid, memory in ((self.k+.01, (13, 15, 17), 1536),
                                (self.k, (13, 15, 18), 1536),
                                (self.k, (13, 15, 17), 0)):
            self.assertIsNone(fold(self.cell, k, grid, memory, 10**7))

    def test_folded_periodic_energies(self):
        q = json.loads((root / "examples/periodic-neo.json").read_text())
        q.update(gradient=False, cores=1, aoMode="reciprocal", toleranceHa=1.e-9,
                 fftMesh=[55]*3, memoryMB=1536, exponents=[2, 4, 8, 16, 32, 64, 128])
        q["bands"].update(mesh=[1]*3, precision=1.e-5)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_GAMMA_RFFT="auto"):
            with patch.dict(os.environ, AETHER_FOLD_IMAGES="off"):
                full = neo["calculate"](copy.deepcopy(q))
            def forbidden(*args, **kwargs):
                raise AssertionError("unexpected full reciprocal grid")
            with patch.dict(os.environ, AETHER_FOLD_IMAGES="auto"), \
                 patch.dict(bloch, reciprocal_grid=forbidden):
                direct = neo["calculate"](copy.deepcopy(q))
        self.assertTrue(direct["converged"] and full["converged"])
        self.assertEqual(direct["aoEvaluation"], "reciprocal")
        for state in ("clamped", "H", "D"):
            self.assertEqual(full[state], direct[state])
