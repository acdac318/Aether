"""Analytical triatomic derivatives and the common open-shell H/D minimum."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
from pyscf import __version__, gto, lib, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/'bridge/jobs.py'))
run = jobs['run']
checks = runpy.run_path(str(root/'bridge/study_checks.py'))


def formyl():
    return dict(task="optfreq", method="uhf", basis="6-31g", charge=0,
                multiplicity=2, cores=1, memoryMB=768,
                atoms=[dict(el="C",x=.02,y=-.01,z=0.),dict(el="O",x=-.01,y=.03,z=1.165),
                       dict(el="H",x=.9,y=-.15,z=-.62)],
                pyscf=dict(optSteps=70, maxCycle=100, convTol=1.e-11, optGradientTol=1.e-5,
                           masses=[0.,0.,1.00782503223], massSets=[[0.,0.,2.01410177812]]))


class BentIsotopes(unittest.TestCase):
    def dispatch(self, q, **env):
        class Captured(Exception):
            pass
        capture = Mock(side_effect=Captured)
        with patch.dict(os.environ, env), patch.dict(run.__globals__, optimize=capture):
            with self.assertRaises(Captured):
                run(q, verbose=0)
        return capture.call_args.kwargs["try_bent"]

    def test_guards(self):
        for settings in (dict(guess="minao"), dict(numericalHessian=True),
                         dict(stability="internal"), dict(diisSpace=7),
                         dict(convTol=1.e-7), dict(damping=.1), dict(maxCycle=30)):
            with self.subTest(settings=settings):
                q = formyl()
                q["pyscf"].update(settings)
                self.assertFalse(self.dispatch(q))
        q = formyl()
        for a,z in zip(q["atoms"], (0.,1.17,-1.08)):
            a.update(x=0., y=0., z=z)
        self.assertFalse(self.dispatch(q))
        for key in ("AETHER_BENT_UHF","AETHER_OPT_SPECTRUM","AETHER_INTERNAL_OPT","AETHER_UHF_OPT"):
            self.assertFalse(self.dispatch(formyl(), **{key:"off"}))
        self.assertFalse(self.dispatch(formyl(), AETHER_OPT_METRIC="identity"))

    @unittest.skipUnless(sys.platform=="win32" and __version__=="2.15.1","qualified HF derivatives")
    def test_mixed_derivatives(self):
        for spin,atoms in ((0,"O 0 0 0;H .04 .81 .61;H 0 -.78 .67"),
                           (1,"C .02 -.01 0;O -.01 .03 1.165;H .9 -.15 -.62"),
                           (2,"H -.48 .92 .1;O 1.23 .03 .02;N 0 .01 0")):
            with self.subTest(spin=spin), lib.with_omp_threads(1), patch.dict(os.environ,
                    AETHER_HESSIAN_SUM_RULE="on", AETHER_TRIAD_HESSIAN="on", AETHER_PAIR_HESSIAN="on"):
                m = gto.M(atom=atoms, basis="6-31g", spin=spin, verbose=0)
                mf = (scf.UHF if spin else scf.RHF)(m)
                mf.chkfile = None
                mf.kernel()
                self.assertTrue(mf.converged)
                h = mf.Hessian()
                args = (h, mf.mo_energy, mf.mo_coeff, mf.mo_occ)
                partial = jobs["_pair_partial_hessian"](*args)
                self.assertIsNotNone(partial)
                np.testing.assert_allclose(partial, h.partial_hess_elec(), rtol=0, atol=5.e-11)
                np.testing.assert_allclose(partial.sum(axis=1),0.,rtol=0,atol=1.e-12)
                np.testing.assert_array_equal(partial,partial.transpose(1,0,3,2))
                self.assertGreater(abs(partial[0,1]-partial[0,1].T).max(),1.e-7)
                np.testing.assert_allclose(jobs["_vacuum_hessian"](h),mf.Hessian().kernel(),atol=5.e-11,rtol=0)
                self.assertNotIn("partial_hess_elec",vars(h))
                with patch.dict(os.environ,AETHER_TRIAD_HESSIAN="off"):
                    self.assertIsNone(jobs["_pair_partial_hessian"](*args))
                with patch.object(h,"max_memory",.01):
                    self.assertIsNone(jobs["_pair_partial_hessian"](*args))

    @unittest.skipUnless(sys.platform=="win32" and __version__=="2.15.1","qualified UHF trajectory")
    def test_formyl(self):
        q=formyl()
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto",
                AETHER_OPT_SPECTRUM="auto", AETHER_BENT_UHF="auto", AETHER_UHF_OPT="auto",
                AETHER_INTERNAL_OPT="auto"):
            self.assertTrue(self.dispatch(q))
            r=run(q,verbose=0)
        self.assertFalse(checks["_molecular_result"](q,r))
        self.assertFalse(checks["observe"](dict(q,kind="pyscf"),r))
        self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
        ex=r["execution"]
        self.assertEqual(ex["optimization"]["metric"],"bent")
        self.assertTrue(ex["uhfBranch"]["spectrumStationary"])
        self.assertLessEqual(ex["uhfBranch"]["spectrumResidual"],1.e-9)
        self.assertEqual(ex["uhfBranch"]["checked"],1+ex["optimization"]["accepted"])
        self.assertGreaterEqual(ex["uhfBranch"]["minOccupiedOverlap"],.92)
        self.assertEqual(r["massSeries"]["uniqueSpectra"],2)
        self.assertLess(r["massSeries"]["variants"][0]["deltaZpeCm"],0.)
