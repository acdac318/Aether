"""Checks for the guarded redundant-internal molecular optimizer."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
opt = runpy.run_path(str(root / "bridge/internal_opt.py"))


class InternalOptimization(unittest.TestCase):
    def test_jacobian_with_wrapped_torsions_and_planar_bends(self):
        x = np.array([[0.,0.,0.], [2.55,0.,0.], [-1.,1.8,0.], [-1.,-1.8,0.],
                      [3.55,1.8,0.], [3.55,-1.8,0.]])
        chart = opt["Internals"]("CCHHHH", x)
        self.assertEqual({c[0] for c in chart.c}, set("rato"))
        _, jac = chart.eval(x)
        for j, axis in enumerate(np.eye(x.size)):
            dx = axis.reshape(x.shape)*1.e-5
            finite = chart.diff(chart.eval(x+dx)[0],chart.eval(x-dx)[0])/2.e-5
            np.testing.assert_allclose(jac[:,j], finite, atol=1.e-8, rtol=1.e-8)

    def test_disconnected_fallback_and_error_propagation(self):
        with self.assertRaises(opt["InvalidChart"]):
            opt["Internals"]("HHHH", np.array([[0.,0.,i] for i in (0.,1.5,8.,9.5)]))
        def evaluate(x):
            if x[0,0] != 0.:
                raise RuntimeError("SCF failed")
            return 1., np.array([[-1.,0.,0.],[1.,0.,0.]])
        with self.assertRaisesRegex(RuntimeError, "SCF failed"):
            opt["minimise"](["H","H"], [[0.,0.,0.],[1.5,0.,0.]], evaluate)

    def test_methanol_with_independent_final_scf(self):
        atoms = [dict(el=s,x=x,y=y,z=z) for s,x,y,z in (
            ("C",0.,0.,0.), ("O",1.42,0.,0.), ("H",-.36,-1.03,0.),
            ("H",-.36,.515,.89), ("H",-.36,.515,-.89), ("H",1.75,.90,0.))]
        spec = dict(method="rhf",task="opt",atoms=atoms,basis="sto-3g",charge=0,
                    multiplicity=1,cores=1,memoryMB=768,
                    pyscf=dict(convTol=1.e-11,optGradientTol=1.e-5,optSteps=40))
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_INTERNAL_OPT="auto",
                                                AETHER_OPT_METRIC="auto"):
            result = jobs["run"](spec, verbose=0)
            info = result["execution"]["optimization"]
            self.assertEqual(info["coordinates"], "redundant-internal")
            self.assertEqual(info["accepted"]+1, len(result["trajectory"]))
            self.assertEqual(info["evaluations"], len(result["trajectory"])+info["rejected"])
            self.assertEqual(info["evaluations"], result["execution"]["scfCalls"])
            self.assertLessEqual(result["maxGradientHaBohr"], spec["pyscf"]["optGradientTol"])
            mol = gto.M(atom=[(a["el"], [a[k] for k in "xyz"]) for a in result["atoms"]],
                        basis=spec["basis"], verbose=0)
            mf = scf.RHF(mol)
            mf.chkfile = None
            mf.conv_tol = 1.e-12
            mf.kernel()
            self.assertTrue(mf.converged)
            self.assertAlmostEqual(result["energy"], mf.e_tot, places=9)
            self.assertLessEqual(abs(mf.nuc_grad_method().kernel()).max(), 1.e-5)


if __name__ == "__main__":
    unittest.main()
