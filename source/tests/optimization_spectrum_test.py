"""The RKS metric changes only the initial Cartesian search curvature."""
import copy
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pyscf
from pyscf import lib
import scipy

root = Path(__file__).resolve().parents[1]
run = runpy.run_path(str(root/"bridge/jobs.py"))["run"]
validate = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


def water():
    xyz = [("O",0.,0.,0.), ("H",.97,-.04,.04), ("H",-.32,.89,.12)]
    return dict(task="optfreq", method="pbe0", basis="6-31g", multiplicity=1,
                charge=0, cores=1, memoryMB=768,
                atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in xyz],
                pyscf=dict(grid=2, convTol=1.e-11, optGradientTol=1.e-5, optSteps=70,
                           masses=[0.,1.00782503223,1.00782503223],
                           massSets=[[0.,2.01410177812,2.01410177812]]))


class SpectrumGuard(unittest.TestCase):
    def metric(self, q, **env):
        class Captured(Exception):
            pass
        capture = Mock(side_effect=Captured)
        with patch.dict(os.environ, env), patch.dict(run.__globals__, optimize=capture):
            with self.assertRaises(Captured):
                run(q, verbose=0)
        return capture.call_args.kwargs["bond_metric"]

    def test_exclusions(self):
        for options in (dict(numericalHessian=True),dict(grid=1),dict(guess="minao"),
                        dict(optGradientTol=1.e-6),dict(convTol=1.e-7),
                        dict(diisSpace=7),dict(maxCycle=30),dict(damping=.1),
                        dict(stability="internal")):
            with self.subTest(options=options):
                q = water()
                q["pyscf"].update(options)
                self.assertFalse(self.metric(q, AETHER_OPT_SPECTRUM="auto"))
        self.assertFalse(self.metric(water(), AETHER_OPT_SPECTRUM="off"))
        q = water()
        q["atoms"][0]["el"] = "N"
        q["atoms"].append(dict(el="H", x=0., y=0., z=-1.))
        for k in ("masses","massSets"):
            del q["pyscf"][k]
        self.assertFalse(self.metric(q, AETHER_OPT_SPECTRUM="auto"))

    @unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0",
                         "qualified analytical spectrum path")
    def test_isotopologues(self):
        q = water()
        plain = copy.deepcopy(q)
        for k in ("masses","massSets"):
            del plain["pyscf"][k]
        self.assertTrue(self.metric(plain, AETHER_OPT_SPECTRUM="auto"))
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_SPECTRUM="auto",
                                                AETHER_OPT_METRIC="auto"):
            actual = run(q,verbose=0)
            with patch.dict(os.environ,AETHER_OPT_SPECTRUM="off"):
                baseline = run(q,verbose=0)
        self.assertEqual(actual["execution"]["optimization"]["metric"],"bond")
        self.assertEqual(baseline["execution"]["optimization"]["metric"],"identity")
        for r in (actual,baseline):
            self.assertEqual(validate(q,r),"")
            self.assertEqual(r["spinSquare"],0.)
            self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
            self.assertEqual(r["massSeries"]["uniqueSpectra"],2)
            self.assertLess(r["massSeries"]["variants"][0]["deltaZpeCm"],0.)
        self.assertLess(actual["execution"]["scfCalls"],baseline["execution"]["scfCalls"])
        self.assertLess(abs(actual["energy"]-baseline["energy"]),1.e-9)
        # Independent relaxation endpoints within the requested force threshold.
        for a,b in ((actual,baseline),(actual["massSeries"]["variants"][0],
                                       baseline["massSeries"]["variants"][0])):
            np.testing.assert_allclose(a["frequencies"],b["frequencies"],atol=.02,rtol=0)
