"""Check the ordinary RKS geometry metric and orbital residual at a soft UHF endpoint."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib, scf, gto
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
check = runpy.run_path(str(root / "bridge/study_checks.py"))["_molecular_result"]


def request(points, method, basis, spin):
    return dict(method=method, basis=basis, charge=0, multiplicity=spin+1, cores=1,
                memoryMB=768, task="opt", atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in points],
                pyscf=dict(maxCycle=100, optSteps=70, convTol=1.e-11, optGradientTol=1.e-5))


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1" and
                     np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "qualified optimization path")
class Stationarity(unittest.TestCase):
    def test_rks_grid_response(self):
        q = request([("O",0.,0.,0.), ("H",.4524,.6032,.586), ("H",-.4524,-.6032,.586)],
                    "pbe","6-31g",0)
        q["pyscf"]["grid"] = 2
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(check(q,r),"")
        self.assertEqual(r["execution"]["optimization"]["metric"],"bond")
        self.assertEqual(r["electronicSettings"]["reference"],"RKS")
        self.assertLess(abs(r["energy"]+76.2998142516),1.e-8)
        self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)
        self.assertEqual(r["trajectory"][-1]["energy"],r["energy"])

    def test_water_radical_endpoint(self):
        q = request([("O",0.,0.,0.), ("H",-.43,.85,.1), ("O",2.8,.1,0.),
                     ("H",1.84,.15,.12), ("H",3.11,.96,.27)],"uhf","sto-3g",1)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto",
                AETHER_OH_WATER_OPT="auto", AETHER_UHF_OPT="auto", AETHER_UHF_ENDPOINT="auto",
                AETHER_FRAGMENT_RADIUS="auto"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(check(q,r),"")
        self.assertEqual(r["trajectory"][-1]["energy"],r["energy"])
        ex = r["execution"]
        info = ex["internalUHF"]
        self.assertGreater(info["minCurvature"],0.)
        self.assertEqual(info["checked"],ex["optimization"]["evaluations"])
        self.assertGreaterEqual(info["endpointChecks"],1)
        self.assertLessEqual(info["endpointResidual"],1.e-9)
        self.assertGreater(info["endpointInitialResidual"],info["endpointResidual"])
        self.assertEqual(ex["stages"][-1]["name"],"UHF-stationarity")
        self.assertAlmostEqual(ex["stages"][-1]["energyHa"],r["energy"],places=12)
        self.assertLess(abs(r["spinSquare"]-.75),.01)


@unittest.skipUnless(pyscf.__version__ == "2.15.1", "plain UHF orbital convention")
class CurvatureGuard(unittest.TestCase):
    def test_reject_indefinite(self):
        mol = gto.M(atom="Li 0 0 0; H 0 0 1.7", basis="sto-3g",verbose=0)
        with lib.with_omp_threads(1):
            mf = scf.UHF(mol)
            mf.chkfile = None
            mf.kernel()
            initial = mf.mo_coeff.copy()
            refine = jobs["_stationary_uhf_endpoint"]
            with patch.object(mf,"get_grad",return_value=np.array([1.e-6])), \
                    patch.dict(refine.__globals__,_uhf_curvature=lambda x:(-np.eye(1),1)):
                with self.assertRaisesRegex(ValueError,"soft orbital"):
                    refine(mf,dict(internalUHF={},stages=[]))
            np.testing.assert_array_equal(initial,mf.mo_coeff)
