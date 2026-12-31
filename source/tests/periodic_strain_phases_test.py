"""Phase factorization for a nonorthogonal, finite-strain Bloch stencil."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import Mock, patch

import numpy as np

here = Path(__file__).resolve().parent
base = runpy.run_path(str(here / "periodic_bloch_strain_test.py"))
neo = base["neo"]


class StrainPhases(unittest.TestCase):
    def test_exact_factor_guard(self):
        cell = Mock()
        cell.atom_coords.return_value = np.array([[.314, .511, .835], [.11, .3, .72]])
        cell.reciprocal_vectors.return_value = np.array([[1., 0., .01], [0., 1., .3], [.02, .1, 2.]])
        grid = (5, 7, 9)
        axes = [np.fft.fftfreq(n) * n for n in grid]
        cell.get_Gv_weights.return_value = None, axes, None
        p = neo["_strain_phases"](cell, grid)
        self.assertEqual(p.shape, (2, 5, 7, 5))
        gv = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1) @ cell.reciprocal_vectors()
        expect = np.exp(-1j * (cell.atom_coords() @ gv.reshape(-1, 3).T))
        np.testing.assert_allclose(p, expect.reshape(2, *grid)[..., :5], atol=6e-15, rtol=0)
        axes[0][1] += .001
        self.assertIsNone(neo["_strain_phases"](cell, grid))
        axes[0] = np.fft.fftfreq(6) * 6
        self.assertIsNone(neo["_strain_phases"](cell, (6, 7, 9)))

    @unittest.skipUnless(os.getenv("AETHER_NEO_GRADIENT"), "Periodic solver")
    def test_strained_scf(self):
        import pyscf
        if pyscf.__version__ != "2.15.1":
            self.skipTest("Guarded PySCF phase convention")
        p, b = neo["validate"](base["job"]())
        cache = dict(bloch=[], stencil=[], starts=0, retries=0, extraCycles=0)
        solve = neo["_solve"]
        with pyscf.lib.with_omp_threads(1):
            solve(dict(p, optimization=None), b, strain_seed=cache)
            s = copy.deepcopy(b)
            s["cell"] = (np.asarray(b["cell"]) @ np.diag([.999, 1., 1.])).tolist()
            for atom in s["atoms"]:
                atom["x"] *= .999
            q = dict(p, gradient=False, optimization=None, aoMode="reciprocal", bands=s)
            with patch.dict(os.environ, AETHER_STRAIN_PHASES="off"):
                ref = solve(q, s, strain_seed=copy.deepcopy(cache))
            spy = Mock(wraps=neo["_strain_phases"])
            with patch.dict(os.environ, AETHER_STRAIN_PHASES="auto", AETHER_STRAIN_HALF="auto"), \
                    patch.dict(solve.__globals__, _strain_phases=spy):
                new = solve(q, s, strain_seed=copy.deepcopy(cache))
            spy.assert_called_once()
            cold = solve(dict(q, radialMode="dense", toleranceHa=1e-11), s)
        for key in ("clamped", "H", "D"):
            self.assertEqual(ref[key], new[key])
            self.assertLess(abs(cold[key]["energyHa"] - new[key]["energyHa"]), 1.e-10)
            self.assertLess(abs(cold[key]["gapEV"] - new[key]["gapEV"]), 1.e-7)


if __name__ == "__main__":
    unittest.main()
