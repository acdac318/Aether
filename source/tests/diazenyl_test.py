"""UHF on bent NNH: stable spin-polarized starts and exact AO-pair curvature."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib, scf
from pyscf.soscf import newton_ah

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))


def request(task="opt", length=1.26):
    atoms = [dict(el=e,x=x,y=y,z=z) for e,x,y,z in (
        ("N",0.,0.,0.), ("N",-.03,.02,length), ("H",.91,.07,-.48))]
    options = dict(convTol=1.e-11, maxCycle=100)
    if task == "opt":
        options.update(optGradientTol=1.e-5, optSteps=70)
    return dict(task=task, method="uhf", basis="6-31g", cores=1, memoryMB=768,
                atoms=atoms, charge=0, multiplicity=2, pyscf=options)


class Stability(unittest.TestCase):
    def test_selection(self):
        for text, expected in (
            ("N 0 0 0; N 0 0 1.26; H .91 .07 -.48",(1,0)),
            ("N 0 0 0; N 0 0 1.26; H 0 0 -1.0",None),
            ("N 0 0 0; N 0 0 1.26; H .8 0 .63",None),
            ("N 0 0 0; N 0 0 2.10; H .91 .07 -.48",None),
            ("O 0 0 0; O 0 0 1.26; H .91 .07 -.48",None)):
            m = gto.M(atom=text, basis="6-31g", spin=1, verbose=0)
            self.assertEqual(jobs["_diazenyl_sites"](m), expected)

    def test_transient_contamination(self):
        branch = dict(reviewOverlap=True, maxSpinExcess=.28)
        notes = checks["observe"](dict(kind="pyscf",multiplicity=2),
                                  dict(spinSquare=.75,execution=dict(diazenylBranch=branch)))
        self.assertIn("spin-expectation-review",notes)
        self.assertIn("branch-change-review",notes)

    @unittest.skipUnless(pyscf.__version__=="2.15.1","PySCF reference")
    def test_pair_curvature(self):
        # Test both spin blocks against a separate Hessian-vector product.
        with lib.with_omp_threads(1):
            m = gto.M(atom="O 0 0 0; O 0 0 1.27; H .91 .07 -.48",
                      basis="6-31g",spin=1,verbose=0)
            mf = scf.UHF(m)
            mf.chkfile = None
            mf.kernel()
            self.assertTrue(mf.converged)
            h, split = jobs["_uhf_curvature"](mf)
            _, hop, _ = newton_ah.gen_g_hop_uhf(mf,mf.mo_coeff,mf.mo_occ,with_symmetry=False)
            rng = np.random.default_rng(221)
            for start,end in [(0,split),(split,len(h)),(0,len(h))]:
                v = np.zeros(len(h))
                v[start:end] = rng.normal(size=end-start)
                np.testing.assert_allclose(h@v, 2*hop(v), atol=1.e-11,rtol=0.)


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1","Windows reference")
@patch.dict(os.environ,AETHER_UHF_OPT="auto",AETHER_OPT_METRIC="auto")
class Diazenyl(unittest.TestCase):
    def test_relax_and_reconstruct(self):
        q = request()
        r = jobs["run"](q,verbose=0)
        self.assertEqual(checks["_molecular_result"](q,r),"")
        ex = r["execution"]
        self.assertEqual(ex["internalUHF"]["checked"], ex["scfCalls"])
        self.assertEqual(ex["diazenylBranch"]["checked"], ex["scfCalls"])
        self.assertGreater(ex["internalUHF"]["minCurvature"],0.)
        self.assertGreater(ex["diazenylBranch"]["minOccupiedOverlap"],.92)
        self.assertTrue(r["optimizationConverged"])
        self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)
        self.assertIn("spin-expectation-review",checks["observe"](dict(q,kind="pyscf"),r))
        weights = ex["spinPairs"]["weightsByMultiplicity"]
        self.assertAlmostEqual(sum((int(k)**2-1)*w/4 for k,w in weights.items()),r["spinSquare"],places=10)
        atoms = [dict(el=p["el"],x=p["y"],y=p["z"],z=p["x"]) for p in reversed(r["atoms"])]
        replay = jobs["run"](dict(request("sp"),atoms=atoms),verbose=0)
        self.assertEqual(replay["execution"]["diazenylBranch"]["sites"],[1,2])
        self.assertAlmostEqual(r["energy"],replay["energy"],places=9)
        self.assertAlmostEqual(r["spinSquare"],replay["spinSquare"],places=5)

    def test_user_start_preserved(self):
        q = request("sp",1.31)
        for options in (dict(guess="minao"),dict(spinSeed=[-1.,1.,0.])):
            r = jobs["run"](dict(q,pyscf=dict(q["pyscf"],**options)),verbose=0)
            self.assertNotIn("diazenylBranch",r["execution"])
        with patch.dict(os.environ,AETHER_UHF_OPT="off"):
            r = jobs["run"](q,verbose=0)
            self.assertNotIn("diazenylBranch",r["execution"])


if __name__=="__main__":
    unittest.main()
