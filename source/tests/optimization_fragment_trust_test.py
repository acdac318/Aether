"""Flexible fragment coordinates, trust region and independent force checks."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import ao2mo, gto, lib, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
check = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]
nhf = "F 0 0 0;H .93 .02 .1;N 2.8 .05 -.08;H 3.11 .9 .33;H 3.28 -.76 .49;H 3.12 -.16 -.99"
ww = "O 0 0 0;H .96 .09 -.04;H -.33 .18 .89;O 2.91 .11 .06;H 3.35 .9 .39;H 3.38 -.63 -.35"


def reference(atom):
    mf = scf.RHF(gto.M(atom=atom, basis="sto-3g", verbose=0))
    mf.chkfile = None
    mf.conv_tol = 1.e-13
    mf.conv_tol_grad = 1.e-10
    mf.kernel()
    assert mf.converged
    return mf


class FlexiblePair(unittest.TestCase):
    def test_invertible_coordinates(self):
        xyz = gto.M(atom=nhf, basis="sto-3g", verbose=0).atom_coords()
        groups = [(0,1),(2,3,4,5)]
        for order in (groups, groups[::-1]):
            chart = jobs["_fragment_chart"](xyz, order)
            zero = np.zeros(xyz.size)
            np.testing.assert_array_equal(chart(zero)[0], xyz.ravel())
            q = np.linspace(-.08,.12,xyz.size)
            _, jac = chart(q)
            self.assertEqual(np.linalg.matrix_rank(jac), xyz.size)
            fd = np.column_stack([(chart(q+p)[0]-chart(q-p)[0])/2.e-5
                                  for p in np.eye(xyz.size)*1.e-5])
            np.testing.assert_allclose(jac, fd, atol=1.e-8, rtol=0)
            invalid = zero.copy()
            invalid[6] = 4.1
            self.assertIsNone(chart(invalid))
            invalid = zero.copy()
            invalid[chart.rotation_end] = -1.6
            self.assertIsNone(chart(invalid))

    def test_rank_one_cap(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_OPT_METRIC="auto",
                AETHER_RHF_DIMER_OPT="auto", AETHER_FRAGMENT_TRUST="auto"):
            mf = reference(ww)
            g = mf.nuc_grad_method().kernel().ravel()
            def metric(force):
                return jobs["_bond_metric"](mf.mol, force, dimer_ref=mf, info={})
            inv = metric(g)
            self.assertGreater(np.linalg.eigvalsh(inv)[0], 0)
            self.assertAlmostEqual(np.linalg.norm((inv@g).reshape(-1,3), axis=1).max(), .35, places=12)
            self.assertIsNone(metric(g*4))
            with patch.dict(os.environ, AETHER_FRAGMENT_TRUST="off"):
                self.assertIsNone(metric(g))

    def test_endpoint_newton(self):
        with lib.with_omp_threads(1):
            mf = reference(ww)
            e0 = mf.e_tot
            mf._eri = ao2mo.restore(1,mf._eri,mf.mol.nao)
            i = np.flatnonzero(mf.mo_occ==2)[-1]
            theta = 1.e-6
            mf.mo_coeff[:,i:i+2] = mf.mo_coeff[:,i:i+2] @ np.array([
                [np.cos(theta),-np.sin(theta)], [np.sin(theta),np.cos(theta)]])
            audit = {}
            self.assertTrue(jobs["_rhf_force_stationarity"](mf,audit))
            record = audit["rhfForceStationarity"]
            self.assertGreater(record["maxInitial"], 1.e-8)
            self.assertLessEqual(record["maxFinal"], 1.e-10)
            self.assertLess(abs(mf.e_tot-e0), 1.e-11)
            self.assertFalse(jobs["_rhf_force_stationarity"](mf,audit))
            mf._eri = None
            self.assertFalse(jobs["_rhf_force_stationarity"](mf,audit))

    def test_soft_water_ammonia(self):
        # A small energy change can accompany a force above tolerance.
        # Require a stationary endpoint without changing charts.
        geometry = ("O 0 0 0;H .96 .09 -.04;H -.33 .18 .89;N 2.91 .11 .06;"
                    "H 3.23 .99 .33;H 3.28 -.76 .49;H 3.12 -.16 -.95")
        with patch.dict(os.environ, AETHER_DIMER_TORSION="off"):
            self.cold_force(geometry, flexible=False)

    def test_cold_force(self):
        self.cold_force(nhf, flexible=True)

    def cold_force(self, geometry, flexible):
        atoms = [dict(el=s,x=float(x),y=float(y),z=float(z))
                 for s,x,y,z in (row.split() for row in geometry.split(";"))]
        q = dict(atoms=atoms,method="rhf",basis="sto-3g",cores=1,memoryMB=768,
                 charge=0,multiplicity=1,task="opt",
                 pyscf=dict(convTol=1.e-11,optGradientTol=1.e-7,maxCycle=100,optSteps=90))
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_RHF_DIMER_OPT="auto",
                AETHER_OPT_METRIC="auto",AETHER_POLYHYDRIDE="auto"):
            result = jobs["run"](q, verbose=0)
            self.assertEqual(check(q,result), "")
            audit = result["execution"]["optimization"]
            if not flexible:
                self.assertNotEqual(audit.get("coordinates"), "flexible-dimer")
            if audit["metric"]=="dimer":
                self.assertEqual(audit["coordinates"], "flexible-dimer")
            mf = reference([(p["el"],[p[k] for k in "xyz"]) for p in result["atoms"]])
            self.assertLess(abs(mf.e_tot-result["energy"]), 1.e-10)
            self.assertLessEqual(abs(mf.nuc_grad_method().kernel()).max(), 1.e-7)


if __name__=="__main__":
    unittest.main()
