"""Neutral UHF geometry checks for compact radicals and an OH–water complex."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
import scipy
from pyscf import lib

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
check = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]
methoxy = [("C",0,0,0), ("O",1.39,.08,.02), ("H",-.4,.96,.01),
           ("H",-.38,-.52,.84), ("H",-.4,-.57,-.85)]
water_oh = [("O",0,0,0), ("H",.93,.07,0), ("H",-.24,.94,.02),
            ("O",2.82,.08,.06), ("H",3.4,.05,.78)]


def request(points):
    return dict(method="uhf", basis="sto-3g", charge=0, multiplicity=2, cores=1, memoryMB=768,
                task="opt", atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in points],
                pyscf=dict(maxCycle=100, optSteps=70, convTol=1.e-11, optGradientTol=1.e-5))


class FragmentChartTest(unittest.TestCase):
    def test_full_jacobian_and_bounds(self):
        xyz = np.array([p[1:] for p in water_oh])/.52917721092
        groups = ((3,4),(0,1,2))
        chart = jobs["_fragment_chart"](xyz, groups)
        np.testing.assert_array_equal(chart(np.zeros(15))[0], xyz.ravel())
        for q in (np.zeros(15), np.linspace(-.22,.18,15)):
            _, jac = chart(q)
            self.assertEqual(np.linalg.matrix_rank(jac), 15)
            diff = np.column_stack([(chart(q+h)[0]-chart(q-h)[0])/2.e-5
                                    for h in np.eye(15)*1.e-5])
            np.testing.assert_allclose(jac, diff, atol=2.e-9, rtol=0.)
        self.assertIsNone(chart(5.*np.eye(15)[6]))
        self.assertIsNone(chart(-2.*np.eye(15)[12]))
        xyz[2] = 2.*xyz[0]-xyz[1]
        self.assertIsNone(jobs["_fragment_chart"](xyz, groups))

    def test_failed_search_keeps_last_accepted_geometry(self):
        x0 = np.zeros(15)
        records = []
        def uphill(x):
            return float(x@x), np.ones(15)
        result = jobs["_relax_fragments"](
            lambda q:(q, np.eye(15)), x0, uphill, records.append, 3, 1.e-5)
        self.assertEqual(records, [])
        np.testing.assert_array_equal(result, x0)


@unittest.skipUnless(pyscf.__version__ == "2.15.1" and
                     np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "tested UHF path")
class RadicalTest(unittest.TestCase):
    def test_optimization(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto"):
            for geom, metric, ref in [(methoxy,"bond",-112.960886699), (water_oh,"dimer",-149.336600926)]:
                with self.subTest(metric=metric):
                    q = request(geom)
                    r = jobs["run"](q,verbose=0)
                    self.assertEqual(check(q,r),"")
                    self.assertLess(abs(r["energy"]-ref),1.e-8)
                    self.assertLess(abs(r["spinSquare"]-.75),.01)
                    self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
                    run = r["execution"]
                    self.assertEqual(run["optimization"]["metric"],metric)
                    report = run["internalUHF"]
                    self.assertEqual(report["checked"],run["optimization"]["evaluations"])
                    self.assertGreater(report["minCurvature"],0)
                    if report["restarts"]:
                        self.assertEqual(report["restarts"],1)
                        self.assertLess(report["initialCurvature"],0)
                        self.assertGreater(report["energyLoweringHa"],0)

    def test_oh_first_in_standard_step_budget(self):
        points = [("O",0,0,0), ("H",-.43,.85,.1), ("O",2.8,.1,0),
                  ("H",1.84,.15,.12), ("H",3.11,.96,.27)]
        q = request(points)
        q["pyscf"]["optSteps"] = 60
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto",
                AETHER_OPT_METRIC="auto", AETHER_OH_WATER_OPT="auto"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(check(q,r),"")
        report = r["execution"]
        opt = report["optimization"]
        self.assertEqual(opt["coordinates"], "oh-water")
        self.assertEqual(report["internalUHF"]["checked"], opt["evaluations"])
        self.assertEqual(opt["evaluations"], len(r["trajectory"])+opt["rejected"])
        self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
        self.assertLess(abs(r["energy"]+149.336600926),1.e-8)
        self.assertLess(abs(r["spinSquare"]-.75),.01)

    def test_default_electronic_guard(self):
        q = dict(request(water_oh), pyscf={})
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto",
                AETHER_OPT_METRIC="auto", AETHER_OH_WATER_OPT="auto"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(check(q,r),"")
        self.assertLessEqual(r["effectiveSCFTolerance"], 1.e-11)
        self.assertLessEqual(r["maxGradientHaBohr"], 3.e-5)

    def test_disable_and_single_point(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="off"):
            r = jobs["run"](request(methoxy),verbose=0)
            self.assertNotIn("internalUHF",r["execution"])
            self.assertEqual(r["execution"]["optimization"]["metric"],"identity")
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto"):
            r = jobs["run"](dict(request(methoxy),task="sp",pyscf=dict(convTol=1.e-11)),verbose=0)
            self.assertNotIn("internalUHF",r["execution"])


if __name__ == "__main__":
    unittest.main()
