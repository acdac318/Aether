"""Steepest-descent secants, rejection and checkpoint publication."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here/"new" if (here/"new/relax.py").exists() else here.parent/"bridge"))
import adaptive
import relax


class TangentTests(unittest.TestCase):
    def test_curvature_in_free_space(self):
        x = np.array([[4., .25, 0.]])
        normal = np.array([[1., 0., 0.]])
        previous = dict(tangent=[[0., -.75, 0.]])
        for k in (1, 2):
            get = lambda g: relax._spectral_scale(x, np.zeros_like(x), g, previous, normal, k)
            self.assertAlmostEqual(get(np.array([[1., .25, 0.]])), .25)
            self.assertIsNone(get(np.array([[1., -.75, 0.]])))
            self.assertIsNone(get(np.array([[0., -1., 0.]])))
            self.assertEqual(get(np.array([[1., -.7499, 0.]])), 4.)
            self.assertEqual(get(np.array([[1., 50., 0.]])), .05)

    def test_accepted_only(self):
        lane = dict(status="ready", steps=2, rejected=0, energy=-2., gradient=.01, trust=.04, q=.8)
        plan = dict(minOverlap=.9, maxSteps=10, trust=.04, gradient=1.e-6)
        trial = dict(energy=-2.01, gradient=.001, overlap=1., q=.8, converged=True,
                     files=[], descentScale=2.)
        self.assertTrue(adaptive.evaluate(lane, trial, plan, Path("first"))[0])
        self.assertEqual(lane["descentScale"], 2.)
        uphill = dict(trial, energy=-1.9, descentScale=3.)
        self.assertFalse(adaptive.evaluate(lane, uphill, plan, Path("rejected"))[0])
        self.assertEqual(lane["descentScale"], 1.)
        self.assertEqual(lane["folder"], "first")
        with self.assertRaises(ValueError):
            adaptive.evaluate(lane, dict(trial, descentScale=float("nan")), plan, Path("invalid"))


class AtomicRetry(unittest.TestCase):
    def test_windows_read_lock(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"state.json"
            original = type(p).replace
            for code, errors, calls in [(5,2,3), (32,1,2), (33,9,7), (13,1,1)]:
                p.write_text("previous",encoding="utf-8")
                attempts = []
                def retry(file, dest):
                    self.assertEqual(p.read_text(), "previous")
                    self.assertEqual(json.loads(file.read_text()), [1])
                    attempts.append(file)
                    if len(attempts) <= errors:
                        exc = PermissionError("test sharing violation")
                        exc.winerror = code
                        raise exc
                    return original(file, dest)
                with patch.object(adaptive,"os",wraps=os) as proxy, patch.object(
                        type(p),"replace",retry), patch.object(adaptive.time,"sleep") as delay:
                    proxy.name = "nt"
                    if errors >= calls:
                        with self.assertRaises(PermissionError):
                            adaptive.atomic(p,[1])
                        self.assertEqual(p.read_text(),"previous")
                    else:
                        adaptive.atomic(p,[1])
                        self.assertEqual(json.loads(p.read_text()),[1])
                    self.assertEqual(proxy.fsync.call_count,1)
                    self.assertEqual(len(attempts),calls)
                    self.assertEqual(delay.call_count,calls-1)


if __name__ == "__main__":
    unittest.main()
