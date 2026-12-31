"""Open-shell and combined Cartesian operations in full numerical spectra."""
import os
import runpy
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf

bridge = Path(__file__).resolve().parents[1]/"bridge"
jobs = runpy.run_path(str(bridge/"jobs.py"))
check = runpy.run_path(str(bridge/"study_checks.py"))["_molecular_result"]


def request(geom, spin, task="freq"):
    return dict(method="uhf" if spin else "rhf", task=task, charge=0,
                atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in geom],
                basis="6-31g", multiplicity=spin+1, cores=1, memoryMB=768,
                pyscf=dict(numericalHessian=True, convTol=1.e-10))


class DisplacementSpin(unittest.TestCase):
    def setUp(self):
        ctx = ExitStack()
        self.addCleanup(ctx.close)
        ctx.enter_context(lib.with_omp_threads(1))
        ctx.enter_context(patch.dict(os.environ,AETHER_DISPLACEMENT_SYMMETRY="on"))

    def compare(self, spec):
        with patch.dict(os.environ,AETHER_DISPLACEMENT_SYMMETRY="off"):
            full = jobs["run"](spec,verbose=0)
        fast = jobs["run"](spec,verbose=0)
        self.assertEqual(check(spec,fast),"")
        self.assertEqual(check(spec,full),"")
        for name in ("atoms","energy","orbitals","spinSquare","dipole","charges"):
            self.assertEqual(full[name],fast[name])
        def all_bands(r):
            return [r["frequencies"]] + [v["frequencies"] for v in r["massSeries"]["variants"]]
        np.testing.assert_allclose(all_bands(full),all_bands(fast),rtol=0,atol=1.e-7)
        audit = fast["numericalHessianAudit"]
        self.assertEqual(full["numericalHessianAudit"]["symmetrySavings"],0)
        self.assertEqual(audit["symmetrySavings"],
                         full["execution"]["scfCalls"]-fast["execution"]["scfCalls"])
        return fast

    def test_mirror_and_mixed_isotopes(self):
        q = request([("N",0.,0.,0.),("H",0.,.785,.608),("H",0.,-.785,.608)],1)
        q["pyscf"]["massSets"]=[[0,2.0141,2.0141],[0,1.007825,2.0141]]
        r = self.compare(q)
        audit = r["numericalHessianAudit"]
        self.assertEqual(audit["gradientEvaluations"],9)
        for k,value in (("maxAsymmetryHaBohr2",float("nan")), ("gradientEvaluations",8),
                        ("symmetrySavings",True), ("maxTranslationDefectHaBohr2",-1.)):
            self.assertIn("Hessian",check(q,dict(r,numericalHessianAudit=dict(audit,**{k:value}))))
        r["execution"]["scfCalls"]+=1
        self.assertIn("SCF count",check(q,r))
        del r["numericalHessianAudit"]
        self.assertEqual(check(q,r),"")  # Previously saved spectra remain readable.

    def test_half_turn_without_one_axis_mirror(self):
        q = request([("O",0.,0.,0.),("H",.4524,.6032,.586),("H",-.4524,-.6032,.586)],0)
        q["pyscf"]["massSets"]=[[0,1.007825,2.0141]]
        self.assertEqual(self.compare(q)["numericalHessianAudit"]["gradientEvaluations"],10)

    def test_translated_triplet_after_relaxation(self):
        q = request([("N",0.,0.,0.),("H",0.,0.,1.04)],2,"optfreq")
        q["pyscf"]["massSets"]=[[0,2.0141]]
        result = self.compare(q)
        self.assertGreaterEqual(result["numericalHessianAudit"]["symmetrySavings"],6)
        self.assertLessEqual(result["maxGradientHaBohr"],3.e-5)

    def test_separate_spin_channels_and_branch_guards(self):
        m = gto.M(atom="N 0 0 0; H 0 .785 .608; H 0 -.785 .608",
                  basis="6-31g", spin=1, verbose=0)
        mf = scf.UHF(m)
        mf.chkfile=None
        mf.kernel()
        self.assertTrue(mf.converged)
        dm = mf.make_rdm1()
        def sym(density=dm, **kw):
            return jobs["_displacement_symmetry"](mf,dict(jobs["DEFAULTS"],**kw),
                                                   m.atom_coords(),density)
        self.assertIn(1,sym()[1])
        changed=dm.copy()
        changed[0,-1,-1]+=.002
        changed[1,-1,-1]-=.002
        np.testing.assert_allclose(changed.sum(axis=0),dm.sum(axis=0),rtol=0,atol=1.e-14)
        self.assertNotIn(1,sym(changed)[1])
        for opts in (dict(spinSeed=[1,0,0]),dict(autoNewton=True),dict(swapAlpha=[1,2]),
                     dict(adaptiveSCF=True),dict(guess="atom"),dict(device="gpu")):
            self.assertEqual(sym(**opts),(False,{}))
        with patch.object(mf,"spin_square",return_value=(1.1,2.)):
            self.assertEqual(sym(),(False,{}))
        mf.mo_energy[1,:]=0.
        self.assertEqual(sym(),(False,{}))


if __name__=="__main__":
    unittest.main()
