"""Triatomic internal coordinates and electronic rollback in the UHF optimizer."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
points = [("O",.1,-.21,0.), ("C",1.24,.08,.01), ("H",1.78,.93,.01)]


def request():
    return dict(method="uhf", task="opt", basis="6-31g", multiplicity=2, charge=0,
                atoms=[dict(el=e, x=x, y=y, z=z) for e,x,y,z in points],
                cores=1, memoryMB=768, pyscf=dict(maxCycle=100, optSteps=70,
                                                convTol=1.e-11, optGradientTol=1.e-5))


class BentChartTest(unittest.TestCase):
    def test_permutations_and_derivative(self):
        for order in ((0,1,2),(2,0,1),(1,2,0)):
            mol = gto.M(atom=[points[i] for i in order], basis="6-31g", spin=1, verbose=0)
            chart = jobs["_bent_chart"](mol)
            xyz = mol.atom_coords()
            np.testing.assert_array_equal(chart(np.zeros(3))[0], xyz.ravel())
            perm = np.argsort(order)
            def shape(x):
                o,c,h = x.reshape(3,3)[perm]
                u,v = h-c, o-c
                a,b = np.linalg.norm(u),np.linalg.norm(v)
                return np.array([a,b,np.arccos(u@v/(a*b))])
            q = np.array([.05,-.09,.08])
            x,j = chart(q)
            np.testing.assert_allclose(shape(x)-shape(xyz), q, atol=1.e-14, rtol=0.)
            np.testing.assert_allclose(x.reshape(3,3)[perm][:2].sum(0), xyz[perm][:2].sum(0),
                                       atol=1.e-14, rtol=0.)
            diff = np.column_stack([(chart(q+h)[0]-chart(q-h)[0])/2.e-5
                                    for h in np.eye(3)*1.e-5])
            np.testing.assert_allclose(j,diff,atol=2.e-9,rtol=0.)
            self.assertEqual(np.linalg.matrix_rank(j),3)
            for dq in ([-2.,0.,0.], [0.,1.5,0.], [0.,0.,1.4]):
                self.assertIsNone(chart(np.array(dq)))

    def test_unsupported_or_ambiguous_shapes(self):
        for geom in ("O 0 0 0; C 0 0 1.2; H 0 0 2.3",
                     "O 0 0 0; C 0 0 1.2; H 0 0 .6",
                     "O 0 0 0; C 0 0 1.2; H 1 0 -.3",
                     "N 0 0 0; N 0 0 1.2; H 1 0 -.3",
                     "O 0 0 0; O 0 0 1.2; H 2 0 -.3"):
            mol = gto.M(atom=geom, basis="6-31g", spin=1, verbose=0)
            self.assertIsNone(jobs["_bent_chart"](mol))


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1",
                     "qualified single-thread PySCF configuration")
class BentRelaxationTest(unittest.TestCase):
    def solve(self, enabled="auto", guess=None):
        q = request()
        if guess:
            q["pyscf"]["guess"] = guess
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto",
                AETHER_OPT_METRIC="auto", AETHER_INTERNAL_OPT="auto", AETHER_BENT_UHF=enabled):
            r = jobs["run"](q,verbose=0)
        self.assertTrue(r["converged"] and r["optimizationConverged"])
        self.assertLessEqual(r["maxGradientHaBohr"], q["pyscf"]["optGradientTol"])
        audit = r["execution"]
        opt = audit["optimization"]
        self.assertEqual(opt["evaluations"],len(r["trajectory"])+opt["rejected"])
        self.assertEqual(opt["evaluations"],audit["scfCalls"])
        return r, opt

    def test_tight_forces_need_new_electronic_gradient(self):
        q = request()
        q["pyscf"].update(convTol=1.e-12,optGradientTol=3.e-7)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_OPT="auto",
                AETHER_OPT_METRIC="auto", AETHER_INTERNAL_OPT="auto", AETHER_BENT_UHF="auto"):
            r = jobs["run"](q,verbose=0)
        info = r["execution"]["bentStationarity"]
        self.assertGreaterEqual(info["endpointChecks"],1)
        self.assertGreater(info["minCurvature"],1.e-5)
        self.assertLessEqual(info["endpointResidual"],1.e-9)
        self.assertEqual(r["trajectory"][-1]["energy"],r["energy"])
        self.assertLessEqual(r["maxGradientHaBohr"],3.e-7)
        self.assertEqual(r["execution"]["stages"][-1]["name"],"UHF-stationarity")

    def test_real_relaxation_and_rollback(self):
        ref, old = self.solve("off")
        self.assertEqual(old["metric"],"identity")
        r, opt = self.solve()
        self.assertEqual(opt["coordinates"],"two-bond-angle")
        self.assertGreaterEqual(opt["minTrialOverlap"],.92)
        self.assertEqual(r["execution"]["positiveUHFTrials"],opt["evaluations"])
        self.assertLess(opt["evaluations"],old["evaluations"])
        self.assertLess(abs(r["energy"]-ref["energy"]),1.e-9)
        self.assertLess(abs(r["spinSquare"]-ref["spinSquare"]),1.e-5)
        scope = jobs["optimize"].__globals__
        with patch.dict(scope, _positive_uhf_trial=unittest.mock.Mock(side_effect=[True, False])):
            retry, budget = self.solve()
        self.assertEqual(budget["bentExit"],"electronic-state")
        self.assertEqual(budget["cartesianRestart"],0)
        self.assertEqual(budget["rejected"],old["rejected"]+1)
        self.assertEqual(retry["trajectory"],ref["trajectory"])
        self.assertEqual(retry["energy"],ref["energy"])
        self.assertNotEqual(self.solve(guess="minao")[1]["metric"],"bent")


if __name__ == "__main__":
    unittest.main()
