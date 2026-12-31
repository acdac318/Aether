"""Spin-sector diagnostics, unseeded open-shell SCF and branch protection."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from scipy.special import eval_jacobi

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
checks = runpy.run_path(str(root / "bridge/study_checks.py"))


def rotation_weights(cross):
    # Direct determinant overlap under spin rotation, integrated against
    # the diagonal Wigner d matrix. Independent of pair probabilities.
    a, b = cross.shape
    spin = a-b
    x, w = np.polynomial.legendre.leggauss(a+2)
    c, s = np.sqrt((1+x)/2), np.sqrt((1-x)/2)
    overlap = [np.linalg.det(np.block([[u*np.eye(a), -v*cross],
                                       [v*cross.T, u*np.eye(b)]])) for u,v in zip(c,s)]
    return [(spin+2*k+1)*.5*np.dot(w*c**spin*eval_jacobi(k,0,spin,x),overlap)
            for k in range(b+1)]


class SpinDecomposition(unittest.TestCase):
    def test_random_determinants(self):
        rng = np.random.default_rng(215)
        for n, na, nb in [(2,1,0),(7,4,2),(13,8,7),(24,8,7),(32,17,14)]:
            a = np.linalg.qr(rng.normal(size=(n,na)))[0]
            b = np.linalg.qr(rng.normal(size=(n,nb)))[0]
            cross = a.T@b
            deficits = np.linalg.eigvalsh(np.eye(nb)-cross.T@cross)
            weights = jobs["_spin_weights"](na-nb, deficits.tolist(), n)
            self.assertAlmostEqual(sum(weights.values()),1.,places=13)
            self.assertGreaterEqual(min(weights.values()),0.)
            expected = rotation_weights(cross)
            values = [weights.get(str(na-nb+1+2*k),0.) for k in range(nb+1)]
            np.testing.assert_allclose(values, expected, rtol=0, atol=1.e-12)

    def test_limits(self):
        self.assertEqual(jobs["_spin_weights"](1,[0.,0.],3), {"2":1.})
        self.assertEqual(jobs["_spin_weights"](1,[1.],3), {"2":2/3, "4":1/3})
        for invalid in ([1.1], [np.nan], [-1.e-6], [.6,.6]):
            self.assertIsNone(jobs["_spin_weights"](1,invalid,3))

    def test_warnings(self):
        info = dict(reviewOverlap=True, maxSpinExcess=.35)
        notes = checks["observe"](dict(kind="pyscf",multiplicity=2),
                                  dict(spinSquare=.75,execution=dict(vinylBranch=info)))
        self.assertIn("spin-expectation-review", notes)
        self.assertIn("branch-change-review", notes)


def vinyl(task="opt", **opts):
    atoms = [dict(el=s,x=x,y=y,z=z) for s,x,y,z in (
        ("C",-.68,.006,0.),("C",.70,.02,.05),("H",-1.12,-.97,.01),
        ("H",-1.19,.94,.02),("H",1.26,.89,-.1))]
    return dict(method="uhf", task=task, charge=0, multiplicity=2, atoms=atoms, basis="sto-3g",
                memoryMB=768, cores=1, pyscf=dict(convTol=1.e-11,maxCycle=100,**opts))


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1", "Windows reference")
@patch.dict(os.environ,AETHER_UHF_OPT="auto",AETHER_OPT_METRIC="auto")
class Vinyl(unittest.TestCase):
    def test_stationarity_and_spin(self):
        q = vinyl(optGradientTol=1.e-5)
        r = jobs["run"](q, verbose=0)
        self.assertEqual(checks["_molecular_result"](q,r),"")
        ex = r["execution"]
        self.assertEqual(ex["vinylBranch"]["checked"],ex["scfCalls"])
        self.assertEqual(ex["internalUHF"]["checked"],ex["scfCalls"])
        self.assertGreater(ex["internalUHF"]["minCurvature"],0.)
        self.assertGreater(ex["vinylBranch"]["minOccupiedOverlap"],.92)
        self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)
        self.assertIn("spin-expectation-review",checks["observe"](dict(q,kind="pyscf"),r))
        self.assertTrue(ex["spinPairs"]["review"])
        weights = ex["spinPairs"]["weightsByMultiplicity"]
        self.assertAlmostEqual(sum((int(k)**2-1)*v/4 for k,v in weights.items()),
                               r["spinSquare"],places=10)
        rotated = [dict(el=p["el"],x=p["y"],y=p["z"],z=p["x"]) for p in reversed(r["atoms"])]
        replay = jobs["run"](dict(vinyl("sp"),atoms=rotated),verbose=0)
        self.assertAlmostEqual(replay["energy"],r["energy"],places=9)
        self.assertAlmostEqual(replay["spinSquare"],r["spinSquare"],places=5)
        self.assertEqual(replay["execution"]["vinylBranch"]["sites"],[3,4])

    def test_declared_guesses_and_nonvinyl(self):
        q = vinyl("sp")
        q["atoms"] = [dict(el=el,x=x,y=y,z=0.) for el,x,y in (
            ("C",0.,0.),("C",1.33,0.),("H",-.53,.94),("H",-.57,-.9),("H",2.08,.76))]
        for settings in [dict(guess="minao"),dict(spinSeed=[-1.,1.,0.,0.,0.])]:
            result = jobs["run"](dict(q,pyscf=dict(q["pyscf"],**settings)),verbose=0)
            self.assertNotIn("vinylBranch",result["execution"])
        for xyz in ((.68,.12,0.), (2.,.1,2.), (1.33,0.,1.1)):
            bad = [dict(p) for p in q["atoms"]]
            bad[-1].update(zip("xyz",xyz))
            m = pyscf.gto.M(atom=[(a["el"],[a[k] for k in "xyz"]) for a in bad],
                            basis="sto-3g",spin=1,verbose=0)
            self.assertIsNone(jobs["_vinyl_sites"](m))


if __name__ == "__main__":
    unittest.main()
