"""Strict diatomic HF geometry steps and branch history."""
import os
from pathlib import Path
import runpy
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
import scipy
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))


def request(els, length, multiplicity):
    return dict(method="uhf" if multiplicity > 1 else "rhf", basis="6-31g", task="opt",
                atoms=[dict(el=el, x=0., y=0., z=i*length) for i, el in enumerate(els)],
                multiplicity=multiplicity, charge=0, cores=1, memoryMB=768,
                pyscf=dict(convTol=1.e-11, optGradientTol=1.e-7, maxCycle=100, optSteps=40))


class BondSCF(unittest.TestCase):
    def test_rejection_does_not_change_the_seed(self):
        mol = gto.M(atom="O 0 0 0; O 0 0 1.4", spin=2, basis="sto-3g", verbose=0)
        audit = dict(bondSCF=dict(predictions=0, resets=0))
        starts = []

        def solve(m, dm):
            starts.append(None if dm is None else dm.item())
            if dm is not None:
                dm[:] = -1
            i = len(starts)
            return SimpleNamespace(mol=m, e_tot=-i, make_rdm1=lambda:np.array([i])), None

        def search(fun, x, *, callback, **kw):
            fun(x)
            fun(x*.9)  # rejected
            fun(x*.95)
            callback(x*.95)
            fun(x*.96)
            callback(x*.96)
            return SimpleNamespace(x=x*.96, success=True, nfev=4)

        def gradient(mf, *args, **kw):
            return np.full((2,3), .1 if mf.e_tot > -4 else 0.)

        with patch("scipy.optimize.minimize", search), patch.dict(
                jobs["optimize"].__globals__, _diatomic_state=lambda mf:False, _hydride_reference=lambda mf:False,
                gradient_driver=lambda mf:mf, _checked_gradient=gradient):
            jobs["optimize"](mol, solve, 10, audit=audit, bond_metric=True, diatomic=True)
        self.assertEqual(starts, [None, 1, 1, 3])
        self.assertEqual(audit["optimization"]["rejected"], 1)
        self.assertEqual(audit["optimization"]["accepted"], 2)

    @unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "SCF path guard")
    def test_stretched_triplet_enters_bond_path(self):
        q = request("OO", 1.35, 3)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_BOND_SCF="auto",
                AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto"):
            r = jobs["run"](q, verbose=0)
            log = r["execution"]["bondSCF"]
            self.assertGreaterEqual(log["cartesianSteps"], 1)
            self.assertGreater(log["predictions"], 0)
            opt = r["execution"]["optimization"]
            self.assertEqual(opt["coordinates"], "inverse-distance")
            self.assertEqual(len(r["trajectory"])+opt["rejected"], opt["evaluations"])
            self.assertLessEqual(r["maxGradientHaBohr"], q["pyscf"]["optGradientTol"])
            m = gto.M(atom=[(a["el"], [a[k] for k in "xyz"]) for a in r["atoms"]],
                      spin=2, basis=q["basis"], verbose=0)
            cold = scf.UHF(m)
            cold.conv_tol = 1.e-13
            cold.conv_tol_grad = 1.e-9
            cold.kernel()
            self.assertTrue(cold.converged)
            self.assertLess(abs(cold.e_tot-r["energy"]), 1.e-10)
            self.assertLess(abs(cold.spin_square()[0]-r["spinSquare"]), 1.e-7)
            self.assertLessEqual(abs(cold.nuc_grad_method().kernel()).max(), q["pyscf"]["optGradientTol"])
            q["pyscf"]["optSteps"] = 2
            with self.assertRaisesRegex(RuntimeError, "step limit"):
                jobs["run"](q, verbose=0)

    def test_explicit_guess_and_reference_switch(self):
        with lib.with_omp_threads(1):
            q = request("NH", 1.18, 3)
            with patch.dict(os.environ, AETHER_BOND_SCF="off"):
                r = jobs["run"](q, verbose=0)
            self.assertNotIn("bondSCF", r["execution"])
            q["pyscf"]["guess"] = "minao"
            s = jobs["run"](q, verbose=0)
            self.assertNotIn("bondSCF", s["execution"])
            self.assertAlmostEqual(r["energy"], s["energy"], places=10)


if __name__ == "__main__":
    unittest.main()
