"""State continuity and exact small-molecule RHF optimization routes."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
transport = jobs["_occupied_transport"]


class OccupiedTransport(unittest.TestCase):
    def setUp(self):
        self.c = np.stack([np.eye(4)]*2)
        self.occ = np.array([[1.,1.,0.,0.],[1.,1.,0.,0.]])
        self.frame = self.c, self.occ

    def test_motion_and_gauge(self):
        x = np.diag([.8,1.,1.,1.])
        mix = self.c.copy()
        mix[:,:2,:2] = [[.6,-.8],[.8,.6]]
        mix[:,2:,2:] = [[0.,1.],[1.,0.]]
        diag = transport(self.frame, (mix,self.occ), x)
        self.assertAlmostEqual(diag["raw"], .8)
        self.assertAlmostEqual(diag["polarMinimum"], 1.)
        self.assertAlmostEqual(diag["basisMinimum"], .8)
        self.assertAlmostEqual(diag["outsideOldSpan"], .36)
        self.assertAlmostEqual(diag["oldVirtualWeight"], 0.)

    def test_exchange_and_rank_loss(self):
        other = self.c.copy()
        other[1] = other[1][:,[0,2,1,3]]
        diag = transport(self.frame, (other,self.occ), np.eye(4))
        self.assertEqual(diag["spin"], "beta")
        self.assertAlmostEqual(diag["polarMinimum"], 0.)
        self.assertAlmostEqual(diag["outsideOldSpan"], 0.)
        self.assertAlmostEqual(diag["oldVirtualWeight"], 1.)
        for x in (np.diag([1.,0.,1.,1.]), np.eye(4)*1.01, np.eye(4)*np.nan):
            self.assertIsNone(transport(self.frame, self.frame, x))
        self.assertIsNone(transport(self.frame, (self.c,self.occ*.5), np.eye(4)))

    @unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1", "Windows tiny RHF")
    def test_water_and_reference(self):
        q = dict(method="rhf", basis="6-31g", charge=0, multiplicity=1, cores=1, memoryMB=768,
                 task="opt", atoms=[dict(el=s, x=x, y=y, z=z) for s,x,y,z in
                                    [("O",0,0,0), ("H",.4524,.6032,.586), ("H",-.4524,-.6032,.586)]],
                 pyscf=dict(maxCycle=100, optSteps=60, convTol=1e-11, optGradientTol=1e-5))
        with patch.dict(os.environ, AETHER_RHF_OPT="auto", AETHER_HF_GRADIENT="auto"):
            fast = jobs["run"](q, verbose=0)
            seeded = jobs["run"](dict(q,pyscf=dict(q["pyscf"],guess="minao")),verbose=0)
        with patch.dict(os.environ, AETHER_RHF_OPT="off", AETHER_HF_GRADIENT="full"):
            ref = jobs["run"](q, verbose=0)
        ex = fast["execution"]
        self.assertEqual(ex["denseRHFCalls"], ex["scfCalls"])
        self.assertEqual(ex["translationGradient"]["calls"], ex["scfCalls"])
        for r in (ref,seeded):
            self.assertNotIn("denseRHFCalls", r["execution"])
            self.assertAlmostEqual(fast["energy"], r["energy"], places=10)
            for u,v in zip(fast["atoms"], r["atoms"]):
                for key in "xyz":
                    self.assertAlmostEqual(u[key], v[key], places=6)
        for r in (fast,ref,seeded):
            self.assertTrue(r["optimizationConverged"])
            self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)


    @unittest.skipUnless(pyscf.__version__ == "2.15.1", "PySCF real triplet response")
    def test_rhf_spin_curvature(self):
        from pyscf import ao2mo, gto, lib, scf
        from pyscf.scf.stability import _gen_hop_rhf_external
        checks = runpy.run_path(str(root / "bridge/study_checks.py"))
        with lib.with_omp_threads(1):
            for geometry in ("H 0 0 0; H 0 0 2.5", "O 0 0 0; H .75 0 .56; H -.75 0 .56"):
                m = gto.M(atom=geometry, basis="sto-3g", verbose=0)
                mf = scf.RHF(m)
                mf.chkfile = None
                mf.kernel()
                self.assertTrue(mf.converged)
                _, _, response, _ = _gen_hop_rhf_external(mf, with_symmetry=False)
                mf._eri = ao2mo.restore(1, mf._eri, m.nao)
                matrix = jobs["_rhf_spin_mode"](mf, mf.make_rdm1())
                ref = np.array([response(x) for x in np.eye(len(matrix))])
                np.testing.assert_allclose(matrix, ref, rtol=0, atol=1.e-11)
                self.assertEqual(np.linalg.eigvalsh(matrix)[0] < -1.e-5, m.natm==2)
        notes = checks["observe"](dict(kind="pyscf",method="rhf",task="opt"),
                                  dict(execution=dict(rhfToUhf=dict(review=True))))
        self.assertIn("rhf-spin-stability-review", notes)
