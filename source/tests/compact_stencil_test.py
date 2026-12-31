"""Finite difference gradients must not carry a no-op integral patch context."""
import copy
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib

bridge = Path(__file__).resolve().parents[1]/"bridge"
run = runpy.run_path(str(bridge/"jobs.py"))["run"]
check = runpy.run_path(str(bridge/"study_checks.py"))["_molecular_result"]


def radical():
    return dict(task="freq", method="uhf", basis="6-31g", charge=0, multiplicity=3,
                cores=1, memoryMB=768, atoms=[
                    dict(el="C",x=.01,y=-.03,z=.07),
                    dict(el="H",x=.06,y=1.02,z=.52),
                    dict(el="H",x=-.1,y=-.99,z=.48)],
                pyscf=dict(numericalHessian=True, convTol=1.e-11,
                           masses=[0.,1.00782503223,1.00782503223],
                           massSets=[[0.,2.01410177812,2.01410177812]]))


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1", "Windows packed IP")
class CompactStencil(unittest.TestCase):
    def test_nonsymmetric_triplet(self):
        ns = run.__globals__
        q = radical()
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_STENCIL="auto",
                AETHER_SMALL_IP="on", AETHER_HF_GRADIENT="auto", AETHER_COMPACT_STENCIL="auto"):
            with patch.dict(os.environ, AETHER_COMPACT_STENCIL="off"), \
                 patch.dict(ns, _small_ip_jk=unreachable):
                before = run(copy.deepcopy(q), verbose=0)
            with patch.dict(ns, _stencil_jk=unreachable):
                fast = run(copy.deepcopy(q), verbose=0)
        for r in (before,fast):
            self.assertEqual(check(q,r),"")
            self.assertEqual(r["execution"]["scfCalls"],19)
            self.assertEqual(r["numericalHessianAudit"]["gradientEvaluations"],18)
            self.assertNotIn("gradientIntegrals", r["numericalHessianAudit"])
        for key in ("energy","spinSquare","orbitals","atoms","dipole","charges"):
            self.assertEqual(fast[key],before[key])
        def spectrum(r):
            return [r["frequencies"],r["massSeries"]["variants"][0]["frequencies"]]
        np.testing.assert_allclose(spectrum(fast),spectrum(before),atol=1.e-7,rtol=0)

    def test_disabled_packed_derivatives(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_SMALL_IP="off"), \
             patch.dict(run.__globals__,_small_ip_jk=unreachable):
            result = run(radical(),verbose=0)
        self.assertEqual(check(radical(),result),"")


def unreachable(*args,**kwargs):
    raise AssertionError("wrong gradient route")


if __name__=="__main__":
    unittest.main()
