"""Open-shell XH2, gas-phase optfreq with one electronic minimum across masses."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pyscf
from pyscf import gto, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / 'bridge/jobs.py'))
run = jobs['run']
checks = runpy.run_path(str(root / 'bridge/study_checks.py'))


def sample(center="N"):
    return dict(method="uhf", task="optfreq", basis="6-31g", charge=0,
                multiplicity=2 if center == "N" else 3, cores=1, memoryMB=768,
                atoms=[dict(el=center,x=0.,y=0.,z=.1),
                       dict(el="H",x=.56,y=.75,z=.04), dict(el="H",x=.58,y=-.83,z=-.1)],
                pyscf=dict(maxCycle=100, optSteps=90, convTol=1.e-11, optGradientTol=1.e-7,
                           masses=[0.,1.007825032,1.007825032],
                           massSets=[[0.,2.014101778,2.014101778],[0.,2.014101778,1.007825032]]))


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1", "Windows UHF modes")
class RadicalModes(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, AETHER_OPT_SPECTRUM="auto", AETHER_INTERNAL_OPT="auto",
                         AETHER_OPT_METRIC="auto", AETHER_UHF_OPT="auto", AETHER_SMALL_IP="auto",
                         AETHER_UHF_ENDPOINT="auto", AETHER_UHF_HYDRIDE="auto")
        env.start()
        self.addCleanup(env.stop)

    def dispatch(self, job):
        class Captured(Exception):
            pass
        spy = Mock(side_effect=Captured)
        with patch.dict(run.__globals__, optimize=spy), self.assertRaises(Captured):
            run(job, verbose=0)
        return spy.call_args.kwargs["internal"]

    def test_scope(self):
        self.assertTrue(self.dispatch(sample()))
        for changes in (dict(guess="minao"),dict(numericalHessian=True),dict(diisSpace=7),
                        dict(convTol=1.e-8),dict(optGradientTol=1.e-5),dict(stability="internal")):
            q = sample()
            q["pyscf"].update(changes)
            self.assertFalse(self.dispatch(q))
        self.assertFalse(self.dispatch(dict(sample(), cores=2)))
        with patch.dict(os.environ, AETHER_OPT_SPECTRUM="off"):
            self.assertFalse(self.dispatch(sample()))
        q = sample()
        q["atoms"][1].update(x=1.,y=0.,z=.1)
        q["atoms"][2].update(x=-1.,y=0.,z=.1)
        self.assertFalse(self.dispatch(q))
        q = sample()
        q["atoms"][2]["x"] = 3.
        self.assertFalse(self.dispatch(q))
        self.assertFalse(jobs["_radical_hydride"](gto.M(atom="C 0 0 0;H 1 0 0;H -.5 .9 0;H -.5 -.9 0",
                                                      spin=1, basis="6-31g", verbose=0)))

    def test_doublet_and_triplet(self):
        for center in ("N","C"):
            with self.subTest(center=center):
                q = sample(center)
                r = run(q, verbose=0)
                self.assertFalse(checks["_molecular_result"](q,r))
                ex = r["execution"]
                self.assertEqual(ex["optimization"]["coordinates"], "redundant-internal")
                self.assertEqual(ex["denseUHFCalls"], ex["scfCalls"])
                self.assertLessEqual(r["maxGradientHaBohr"], q["pyscf"]["optGradientTol"])
                branch = ex["uhfBranch"]
                self.assertTrue(branch["spectrumStationary"])
                self.assertLessEqual(branch["spectrumResidual"], 1.e-9)
                self.assertGreaterEqual(branch["minOccupiedOverlap"], .92)
                self.assertEqual(branch["checked"], len(r["trajectory"]))
                self.assertFalse(branch.get("reviewSpin") or branch.get("reviewOverlap"))
                self.assertEqual(r["massSeries"]["uniqueSpectra"], 3)
                self.assertGreater(min(r["frequencies"]), 0.)
                with patch.dict(os.environ, AETHER_OPT_SPECTRUM="off"):
                    old = run(q,verbose=0)
                self.assertLess(abs(old["energy"] - r["energy"]), 1.e-10)
                self.assertLess(abs(old["spinSquare"] - r["spinSquare"]), 1.e-6)
                for a,b in zip((r,*r["massSeries"]["variants"]),(old,*old["massSeries"]["variants"])):
                    np.testing.assert_allclose(a["frequencies"],b["frequencies"],atol=.01,rtol=0)
                mol = gto.M(atom=[(a["el"], [a[k] for k in "xyz"]) for a in r["atoms"]],
                            spin=q["multiplicity"]-1, basis=q["basis"], verbose=0)
                cold = scf.UHF(mol)
                cold.chkfile = None
                cold.conv_tol, cold.conv_tol_grad = 1.e-13, 1.e-8
                cold.kernel()
                self.assertTrue(cold.converged)
                self.assertLess(abs(cold.e_tot-r["energy"]),1.e-10)
                self.assertLessEqual(abs(cold.nuc_grad_method().kernel()).max(),1.e-7)


if __name__ == "__main__":
    unittest.main()
