"""UKS preconditioning must preserve the force and isotope-spectrum contracts."""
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
run = runpy.run_path(str(root / "bridge/jobs.py"))["run"]
checks = runpy.run_path(str(root / "bridge/study_checks.py"))


def radical(element="N"):
    h, d = 1.00782503223, 2.01410177812
    return dict(task="optfreq", method="pbe0", basis="6-31g",
                multiplicity=2 if element=="N" else 3, charge=0, cores=1, memoryMB=768,
                atoms=[dict(el=element,x=0.,y=0.,z=0.), dict(el="H",x=.95,y=.04,z=.08),
                       dict(el="H",x=-.37,y=.9,z=.04)],
                pyscf=dict(grid=2, optSteps=70, maxCycle=100, convTol=1.e-11, optGradientTol=1.e-5,
                           masses=[0.,h,h], massSets=[[0.,d,h],[0.,h,d],[0.,d,d]]))


class UKSSpectrum(unittest.TestCase):
    def dispatch(self, q, **env):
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
                q = radical()
                q["pyscf"].update(options)
                self.assertFalse(self.dispatch(q,AETHER_OPT_SPECTRUM="auto",AETHER_UKS_METRIC="auto"))
        self.assertFalse(self.dispatch(radical(), AETHER_OPT_SPECTRUM="off"))
        self.assertFalse(self.dispatch(radical(), AETHER_UKS_METRIC="off"))

    @unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0",
                         "qualified UKS analytical spectrum worker")
    def test_analytical_isotopes(self):
        q = radical()
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto",
                AETHER_OPT_SPECTRUM="auto", AETHER_UKS_METRIC="auto"):
            self.assertTrue(self.dispatch(radical("C")))
            result = run(q, verbose=0)
        self.assertFalse(checks["_molecular_result"](q,result))
        self.assertFalse(checks["observe"](dict(q,kind="pyscf"),result))
        self.assertFalse(result["numericalHessian"])
        self.assertTrue(result["optimizationConverged"])
        self.assertLessEqual(result["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
        audit = result["execution"]
        self.assertEqual(audit["optimization"]["metric"], "bond")
        self.assertEqual(audit["uksBranch"]["checked"],len(result["trajectory"]))
        self.assertGreater(audit["uksBranch"]["minOccupiedOverlap"],.92)
        series = result["massSeries"]
        self.assertEqual(series["uniqueSpectra"],4)
        primary = result["frequencies"]
        self.assertEqual(len(primary),3)
        self.assertGreater(min(primary),0)
        for weights,row in zip(q["pyscf"]["massSets"],series["variants"],strict=True):
            self.assertEqual(weights[1:],row["masses"][1:])
            self.assertEqual(row["imaginaryCount"],0)
            self.assertLess(row["deltaZpeCm"],0)
            self.assertAlmostEqual(row["deltaZpeCm"],.5*(sum(row["frequencies"])-sum(primary)),places=9)


if __name__=="__main__":
    unittest.main()
