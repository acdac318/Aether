"""Exact row reuse across the +/- deformations of a periodic stress stencil."""
from pathlib import Path
import runpy
import unittest
import numpy as np

root = Path(__file__).resolve().parents[1]
reuse = runpy.run_path(str(root / "bridge/gamma_fields.py"))["_strain_table"]


class StrainTableTests(unittest.TestCase):
    def setUp(self):
        self.cache = []
        self.radii = np.arange(17003, dtype=float) / 16
        self.coeff = np.linspace(-.55, .7, len(self.radii))
        self.widths = -np.geomspace(.001, .01, 15)

    def table(self, radii, coeff, widths=None):
        visits = []
        if widths is None:
            widths = self.widths

        def build(block):
            visits.append(np.size(radii[block]))
            return np.expm1(radii[block, None] * widths) * coeff[block, None]

        expected = build(slice(None))
        visits.clear()
        table = reuse(self.cache, radii, widths, coeff, build)
        np.testing.assert_array_equal(table.view(np.uint64), expected.view(np.uint64))
        self.assertTrue(table.flags.c_contiguous)
        self.assertLessEqual(len(self.cache), 2)
        return sum(visits)

    def test_exact_keys_and_alternating_signs(self):
        r, c = self.radii, self.coeff
        self.assertEqual(self.table(r, c), len(r))
        self.assertEqual(self.table(r + .01, -c), len(r))
        r[37] = np.nextafter(r[37], np.inf)
        c[200] = np.nextafter(c[200], np.inf)
        self.assertEqual(self.table(r, c), 2)
        self.assertEqual(self.table(r + .01, -c), 2)
        self.assertEqual(self.table(r, c), 0)
        self.assertEqual(self.table(r, c, self.widths * 2), len(r))
        self.assertEqual(self.table(r[7:], c[7:]), 0)
        self.assertEqual(self.table(r + r.size, c), len(r))

    def test_partial_reuse_and_budget(self):
        r, c = self.radii, self.coeff
        self.table(r, c)
        self.table(r, c)
        moved = r.copy()
        moved[::2] += .001
        self.assertEqual(self.table(moved, c), len(r[::2]))
        self.assertEqual(self.table(r[:40], c[:40]), 40)
        self.assertIsNone(self.cache[-1])
        self.assertEqual(self.table(r, c, -np.ones(37)), len(r))
        self.assertEqual(self.cache, [None, None])
        self.assertEqual(self.table(r, c), len(r))


    def test_fresh_stencil_and_opt_out(self):
        import json
        import os
        from unittest.mock import patch
        from pyscf import lib
        neo = runpy.run_path(str(root / "bridge/periodic_neo.py"))
        job = json.loads((root / "examples/periodic-neo.json").read_text())
        job.update(gradient=False, cores=1, aoMode="reciprocal", toleranceHa=1.e-9,
                   fftMesh=[55]*3, memoryMB=1536)
        job["bands"].update(mesh=[1]*3, precision=1.e-5)
        cache = dict(starts=0, retries=0, extraCycles=0, stencil=[])
        def point(on):
            with patch.dict(os.environ, AETHER_STRAIN_TABLES=on), lib.with_omp_threads(1):
                return neo["_solve"](*neo["validate"](job), strain_seed=cache)
        point("auto")
        self.assertEqual(len(cache["radialTables"]), 1)
        point("off")
        self.assertNotIn("radialTables", cache)
