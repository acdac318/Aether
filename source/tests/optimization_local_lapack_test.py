"""Equivalence of small Pulay histories and fragment relaxation safeguards."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))


class LocalOptimization(unittest.TestCase):
    def test_pulay_histories(self):
        rng = np.random.default_rng(331)
        for spin in (False, True):
            for relative in (False, True):
                pair = []
                for fast in (False, True):
                    typ = jobs["_small_cdiis_type"](fast)
                    solver = (jobs["_relative_cdiis_type"](typ) if relative else typ)()
                    solver.Corth = np.eye(8)
                    pair.append(solver)
                s = np.eye(8)
                shape = (2,8,8) if spin else (8,8)
                for i in range(16):
                    if i != 1:  # force one exactly dependent pair
                        d = rng.standard_normal(shape)
                        d = (d+d.swapaxes(-1,-2)) * (1.e-6 if relative else .01)
                        f = rng.standard_normal(shape)
                        f = f+f.swapaxes(-1,-2)
                    np.testing.assert_array_equal(*(obj.update(s,d,f) for obj in pair))
                    np.testing.assert_array_equal(pair[0]._H,pair[1]._H)

    @unittest.skipUnless(os.name == "nt", "Windows adaptive fragment path")
    def test_radius_and_invalid_step(self):
        def solve(mode, reject=False):
            points = []
            invalid = []
            def chart(q):
                if reject and points and q[0]-points[-1][0] > .26:
                    invalid.append(True)
                    return None
                return q,np.eye(15)
            def evaluate(x):
                grad = np.zeros(15)
                grad[0] = x[0]-2.
                return .5*grad[0]**2,grad
            with patch.dict(os.environ,AETHER_FRAGMENT_RADIUS=mode):
                x = jobs["_relax_fragments"](chart,np.zeros(15),evaluate,points.append,20,1.e-8,tight_scf=True)
            self.assertLess(abs(x[0]-2.),1.e-8)
            self.assertTrue(np.all(np.diff([evaluate(p)[0] for p in points])<0))
            self.assertEqual(reject, bool(invalid))
            return len(points)
        self.assertLess(solve("auto"),solve("fixed"))
        solve("auto",True)
