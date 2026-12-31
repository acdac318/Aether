"""Keep the full Hermitian row layout when part of a Bloch mesh is real."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import Mock, patch

import numpy as np

base = runpy.run_path(str(Path(__file__).resolve().with_name("periodic_bloch_strain_test.py")))
neo = base["neo"]


class BlochRowBuffers(unittest.TestCase):
    def test_mixed_k_tail_and_tiny_density(self):
        rng = np.random.default_rng(297)
        n = 8192 + 7
        a = rng.normal(size=(2, n, 3)) + 1j * rng.normal(size=(2, n, 3))
        a[0].imag.fill(0.)
        a[:, ::11] *= 1e-15
        kw = np.array([1/3, 2/3])
        c = rng.normal(size=(2, 3, 1)) + 1j * rng.normal(size=(2, 3, 1))
        dm = 2 * c @ c.conj().transpose(0, 2, 1)
        f = rng.normal(size=n)
        pairs = neo["_BlochPairs"]
        for imag in (0., 1e-20):
            a[0, -1, 1] = .5 + 1j * imag
            original = a.copy()
            np.testing.assert_array_equal(neo["_bloch_gram"](a), a.conj().transpose(0, 2, 1) @ a)
            ref = pairs(a, kw, lambda: None)
            spy = Mock(wraps=neo["_real_gamma_rows"])
            with patch.dict(pairs.__init__.__globals__, _real_gamma_rows=spy):
                got = pairs(a, kw, lambda: None, real_gamma=True)
            self.assertEqual(spy.call_count, int(imag == 0.))
            self.assertEqual(got.rows.shape, (18, n))
            np.testing.assert_array_equal(got.rows, ref.rows)
            np.testing.assert_array_equal(got.bound, ref.bound)
            np.testing.assert_array_equal(got.matrix(f), ref.matrix(f))
            rho = got.density(dm, a, c)
            np.testing.assert_array_equal(rho, ref.density(dm, a, c))
            self.assertTrue(np.all(rho[::11] <= got.bound[::11]))
            np.testing.assert_array_equal(a, original)

    @unittest.skipUnless(os.getenv("AETHER_NEO_GRADIENT"), "Periodic solver")
    def test_strain_energy_and_scf_history(self):
        import pyscf
        if pyscf.__version__ != "2.15.1":
            self.skipTest("Guarded real AO plan")
        p, b = neo["validate"](base["job"]())
        solve = neo["_solve"]
        cache = dict(bloch=[], stencil=[], starts=0, retries=0, extraCycles=0)
        with pyscf.lib.with_omp_threads(1):
            solve(dict(p, optimization=None), b, strain_seed=cache)
            s = copy.deepcopy(b)
            s["cell"] = (np.asarray(b["cell"]) @ np.diag([.999, 1., 1.])).tolist()
            for atom in s["atoms"]:
                atom["x"] *= .999
            q = dict(p, gradient=False, optimization=None, aoMode="reciprocal", bands=s)
            spy = Mock(wraps=neo["_real_gamma_rows"])
            with patch.dict(solve.__globals__, _real_gamma_rows=spy):
                with patch.dict(os.environ, AETHER_BLOCH_ROW_BUFFERS="off"):
                    old = solve(q, s, strain_seed=copy.deepcopy(cache))
                spy.assert_not_called()
                with patch.dict(os.environ, AETHER_BLOCH_ROW_BUFFERS="auto"):
                    new = solve(q, s, strain_seed=copy.deepcopy(cache))
                spy.assert_called_once()
        for state in ("clamped", "H", "D"):
            self.assertEqual(old[state], new[state])


if __name__ == "__main__":
    unittest.main()
