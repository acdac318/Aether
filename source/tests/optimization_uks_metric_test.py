"""Restricted eligibility, transport and branch monitoring of UKS geometry steps."""
from pathlib import Path
from types import SimpleNamespace
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
checks = runpy.run_path(str(root / "bridge/study_checks.py"))


class UKSMetric(unittest.TestCase):
    def test_filter(self):
        allowed = jobs["_uks_hydride"]
        mol = SimpleNamespace(natm=3, charge=0, spin=1, atom_charges=lambda: [1,7,1])
        opts = dict(grid=2, stability="none", optGradientTol=1.e-5, convTol=1.e-11,
                    maxCycle=100, diisSpace=8)
        with patch.dict(os.environ, AETHER_UKS_METRIC="auto"):
            self.assertTrue(allowed(mol, "opt", opts))
            self.assertFalse(allowed(mol, "optfreq", opts))
            for args in (dict(grid=1), dict(grid=3), dict(convTol=1.e-8),
                         dict(optGradientTol=1.e-7), dict(stability="internal"), dict(maxCycle=10)):
                self.assertFalse(allowed(mol, "opt", dict(opts, **args)))
            mol.spin = 2
            self.assertFalse(allowed(mol, "opt", opts))
            mol.atom_charges = lambda: [6,1,1]
            self.assertTrue(allowed(mol, "opt", opts))
            mol.charge = 1
            self.assertFalse(allowed(mol, "opt", opts))
        mol.charge = 0
        with patch.dict(os.environ, AETHER_UKS_METRIC="off"):
            self.assertFalse(allowed(mol, "opt", opts))

    def test_transport(self):
        bound = jobs["_uks_metric_scale"]
        with lib.with_omp_threads(1):
            m = gto.M(atom='N 0 0 0;H 1 0 0;H -.3 .9 .1', spin=1,
                      basis='6-31g', verbose=0)
            x = np.linalg.inv(np.linalg.cholesky(m.intor_symmetric("int1e_ovlp"))).T
            occ = np.array([np.arange(m.nao)<n for n in m.nelec])
            mf = SimpleNamespace(mol=m, mo_coeff=[x,x], mo_occ=occ)
            xyz = m.atom_coords()
            self.assertEqual(bound(mf, np.zeros(9)), 1.)
            self.assertIn(bound(mf, .23*np.eye(9)[0]), (.75,.5,.25))
            self.assertIsNone(bound(mf, np.full(9, 20.)))
            np.testing.assert_array_equal(xyz, m.atom_coords())

    def test_review(self):
        # The final spin alone need not show the intermediate excursion.
        q = dict(kind="pyscf", multiplicity=2)
        r = dict(spinSquare=.75, execution=dict(uksBranch=dict(
            reviewOverlap=True, maxSpinExcess=.11, minGapHa=1.e-6)))
        self.assertCountEqual(checks["observe"](q,r), [
            "spin-expectation-review", "small-orbital-gap-review", "branch-change-review"])

    @unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0",
                         "qualified UKS geometry worker")
    def test_radical(self):
        q = dict(task="opt", method="pbe0", basis="6-31g", multiplicity=2, charge=0,
                 cores=1, memoryMB=768, atoms=[dict(el="N",x=0.,y=0.,z=0.),
                   dict(el="H",x=.95,y=.04,z=.08), dict(el="H",x=-.37,y=.9,z=.04)],
                 pyscf=dict(grid=2, optSteps=70, maxCycle=100,
                            convTol=1.e-11, optGradientTol=1.e-5))
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto",
                                                AETHER_UKS_METRIC="auto"):
            r = jobs["run"](q, verbose=0)
        self.assertFalse(checks["_molecular_result"](q,r))
        self.assertFalse(checks["observe"](dict(q,kind="pyscf"),r))
        ex = r["execution"]
        self.assertEqual(ex["optimization"]["metric"], "bond")
        self.assertEqual(ex["uksBranch"]["checked"], len(r["trajectory"]))
        self.assertGreater(ex["uksBranch"]["minOccupiedOverlap"], .92)
        self.assertLessEqual(r["maxGradientHaBohr"], 1.e-5)
        self.assertLess(abs(r["energy"] + 55.7837459194), 1.e-8)
        self.assertLess(abs(r["spinSquare"] - .7522575), 1.e-5)


if __name__ == "__main__":
    unittest.main()
