"""A rejected step must change even when its length is below the trust radius."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bridge"))
import adaptive


class AdaptiveRetry(unittest.TestCase):
    def trial(self, gradient=.01, optimizer="steepest", reason="energy"):
        lane = dict(steps=1, trust=.04, gradient=gradient, energy=-1., q=1., rejected=0)
        trial = dict(gradient=.02, energy=-.9 if reason=="energy" else -1.1,
                     overlap=1. if reason=="energy" else .5, converged=True, q=1.)
        plan = dict(optimizer=optimizer, minOverlap=.95)
        ok, _ = adaptive.evaluate(lane, trial, plan, None)
        self.assertFalse(ok)
        self.assertEqual(lane["gradient"], gradient)
        self.assertEqual(lane["energy"], -1.)
        self.assertEqual(lane["trust"], .02)
        return lane, trial, plan

    def test_short_rejected_step_and_resume(self):
        for cause in ("energy", "overlap"):
            lane, trial, plan = self.trial(reason=cause)
            self.assertEqual(lane["descentScale"], .175)
            resumed = json.loads(json.dumps(lane))
            self.assertFalse(adaptive.evaluate(resumed, trial, plan, None)[0])
            self.assertEqual(resumed["descentScale"], .0875)
            self.assertEqual(lane["descentScale"], .175)

    def test_other_backtracking_is_unchanged(self):
        self.assertNotIn("descentScale", self.trial(gradient=.2)[0])
        self.assertNotIn("descentScale", self.trial(optimizer="lbfgs")[0])


if __name__ == "__main__":
    unittest.main()
