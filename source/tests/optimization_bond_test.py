"""Diatomic HF optimization and recovery of a rejected electronic trial."""
import os
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib, gto, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))


def request(el, r, mult, tolerance=1.e-5):
    return dict(method="uhf" if mult > 1 else "rhf", task="opt", basis="6-31g",
                atoms=[dict(el=el,x=0.,y=0.,z=x) for x in (0.,r)],
                multiplicity=mult, charge=0, cores=1, memoryMB=768,
                pyscf=dict(convTol=1.e-12, optGradientTol=tolerance, maxCycle=100, optSteps=35))


class BondPath(unittest.TestCase):
    @unittest.skipUnless(pyscf.__version__ == "2.15.1", "optimizer guard")
    def test_open_shell_force_and_restart_controls(self):
        q = request("O",1.22,3,1.e-7)
        with lib.with_omp_threads(1):
            with patch.dict(os.environ,AETHER_OPT_METRIC="auto",AETHER_UHF_OPT="auto"):
                r = jobs["run"](q, verbose=0)
            self.assertFalse(checks["_molecular_result"](q,r))
            audit = r["execution"]["optimization"]
            self.assertEqual(audit.get("coordinates"),"inverse-distance")
            self.assertEqual(audit["evaluations"],len(r["trajectory"])+audit["rejected"])
            m = gto.M(atom=[("O",[a[k] for k in "xyz"]) for a in r["atoms"]],
                      spin=2, basis=q["basis"], verbose=0)
            ref = scf.UHF(m)
            ref.chkfile = None
            ref.conv_tol = 1.e-13
            ref.conv_tol_grad = 1.e-8
            ref.kernel()
            self.assertTrue(ref.converged)
            self.assertLessEqual(np.max(abs(ref.nuc_grad_method().kernel())),1.e-7)
            self.assertLess(abs(ref.e_tot-r["energy"]),1.e-10)
            self.assertLess(abs(ref.spin_square()[0]-r["spinSquare"]),1.e-6)
            with patch.dict(os.environ,AETHER_OPT_METRIC="identity"):
                old = jobs["run"](request("O",1.22,3), verbose=0)
            self.assertNotIn("coordinates",old["execution"]["optimization"])
            self.assertLess(abs(old["energy"]-r["energy"]),1.e-9)

    def test_rejection_restores_start_and_checks_transverse_gradient(self):
        x = np.array([0.,0.,0.,2.,0.,0.])
        grad = np.array([-.04,0.,0.,.04,0.,0.])
        mf = object()
        last = dict(x=x.copy(),mf=mf,grad=grad,target=SimpleNamespace(e_tot=-1.))
        calls = []
        def trial(point):
            self.assertIs(last["mf"], mf)
            calls.append(point)
            last.update(x=point, mf=object(), target=SimpleNamespace(e_tot=-.99))
            return -.99, -grad
        with patch.dict(jobs["_bond_relax"].__globals__,_diatomic_state=lambda _:True):
            y,count = jobs["_bond_relax"](x,last,trial,self.fail,5,1.e-5)
            self.assertEqual(count,2)
            np.testing.assert_array_equal(x,y)
            self.assertIs(last["mf"],mf)
            last["grad"][1]=.001
            _,count = jobs["_bond_relax"](x,last,self.fail,self.fail,5,1.e-5)
            self.assertEqual(count,0)

    @unittest.skipUnless(pyscf.__version__ == "2.15.1", "optimizer guard")
    def test_limit_and_cold_path(self):
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC="auto"):
            q = request("N",1.22,1)
            q["pyscf"]["optSteps"]=1
            with self.assertRaisesRegex(RuntimeError,"step limit"):
                jobs["run"](q,verbose=0)
            q = request("N",1.11,1)
            r = jobs["run"](q,verbose=0)
            self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)
            self.assertFalse(checks["_molecular_result"](q,r))
            self.assertEqual(r["execution"]["optimization"]["coordinates"],"inverse-distance")


if __name__=="__main__":
    unittest.main()
