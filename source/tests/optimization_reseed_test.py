"""Unseeded stretched doublet and accepted-path diagnostics."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import pyscf
from pyscf import lib

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))


def request():
    return dict(method="uhf", task="opt", basis="6-31g", multiplicity=2, charge=0,
                atoms=[dict(el="O",x=.01,y=1.29,z=0), dict(el="H",x=1.04,y=-.55,z=.23),
                       dict(el="C",x=.02,y=.01,z=.01)],
                cores=1, memoryMB=768, pyscf=dict(maxCycle=100, optSteps=70,
                                               convTol=1.e-11, optGradientTol=1.e-5))


class ReviewTest(unittest.TestCase):
    def test_review_on_earlier_accepted_step(self):
        sample = dict(spinSquare=.75, execution=dict(uhfBranch=dict(maxSpinExcess=.25,
                       minGapHa=.000001, reviewOverlap=True)))
        notes = checks["observe"](dict(kind="pyscf",multiplicity=2), sample)
        self.assertIn("spin-expectation-review", notes)
        self.assertIn("branch-change-review", notes)
        self.assertIn("small-orbital-gap-review", notes)


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1",
                     "qualified single-thread PySCF configuration")
class ReseedTest(unittest.TestCase):
    def solve(self, q, option="auto"):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto",
                AETHER_OPT_METRIC="auto", AETHER_INTERNAL_OPT="auto", AETHER_BENT_UHF="auto",
                AETHER_UHF_RESEED=option):
            return jobs["run"](q, verbose=0)

    def test_stalled_start(self):
        q = request()
        r = self.solve(q)
        audit = r["execution"]
        stages = audit["stages"]
        branch = audit["uhfBranch"]
        self.assertFalse(stages[0]["converged"])
        self.assertTrue(stages[1]["converged"])
        self.assertLessEqual(stages[0]["cycles"]+stages[1]["cycles"],q["pyscf"]["maxCycle"])
        self.assertEqual(branch["reseeds"],1)
        self.assertEqual(branch["firstSpinReviewStep"],0)
        self.assertEqual(branch["curvatureFloorHa"],1.e-5)
        self.assertGreaterEqual(branch["minOccupiedOverlap"],.92)
        self.assertEqual(branch["checked"],len(r["trajectory"]))
        self.assertTrue(r["converged"] and r["optimizationConverged"])
        self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
        self.assertLess(abs(r["spinSquare"]-.75),.1)
        self.assertIn("spin-expectation-review",checks["observe"](dict(kind="pyscf",multiplicity=2),r))
        self.assertEqual(audit["scfCalls"],len(r["trajectory"])+audit["optimization"]["rejected"])

    def test_explicit_or_short_start(self):
        for kw,option in [({"guess":"minao"},"auto"), ({"maxCycle":50},"auto"), ({},"off")]:
            q=request()
            q["pyscf"].update(kw)
            with self.subTest(kw=kw,option=option):
                with patch.dict(jobs["run"].__globals__,_polarized_minao=unittest.mock.Mock(
                        side_effect=AssertionError("unexpected guess override"))):
                    with self.assertRaisesRegex(RuntimeError,"SCF did not converge"):
                        self.solve(q,option)


if __name__=="__main__":
    unittest.main()
