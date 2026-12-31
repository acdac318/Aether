"""Water donor / pyramidal acceptor: rotations, soft modes and complete accounting."""
import copy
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
check = runpy.run_path(str(root / "bridge/study_checks.py"))["_molecular_result"]
xyz = np.array([[0.,0.,0.],[.96,.09,-.04],[-.33,.18,.89],[2.91,.11,.06],
                [3.23,.99,.33],[3.28,-.76,.49],[3.12,-.16,-.95]])
groups = [[0,1,2],[3,4,5,6]]


class Rotor(unittest.TestCase):
    def test_covariance(self):
        x = xyz/.529177210903
        rot = np.array([[.6,0.,-.8],[0.,1.,0.],[.8,0.,.6]])
        seeds = jobs["_rotor_seeds"](x, groups)
        self.assertEqual(len(seeds),2)
        projected = jobs["_rotor_seeds"](x@rot+1., [[0,2,1],[3,6,5,4]])
        self.assertEqual(len(projected),2)
        for a, b in zip(seeds,projected):
            y = a.reshape(-1,3)
            np.testing.assert_allclose(y@rot+1.,b.reshape(-1,3),rtol=0,atol=1.e-13)
            z = np.cross(y[1]-y[0],y[2]-y[0])
            heights = np.sort((y[4:]-y[0])@z)
            np.testing.assert_allclose(heights,-heights[::-1],rtol=0,atol=1.e-13)
            chart = jobs["_fragment_chart"](y,groups)
            self.assertEqual(np.linalg.matrix_rank(chart(np.zeros(x.size))[1]),x.size)
        # A donor pointing away and a reversed pyramid are out of domain.
        for indices, center in (([1,2],0),([4,5,6],3)):
            y = x.copy()
            y[indices] = 2*y[center]-x[indices]
            self.assertFalse(jobs["_rotor_seeds"](y,groups))

    def test_pyramid_restart_transports_a_positive_metric(self):
        x = xyz/.529177210903
        start, _ = jobs["_rotor_seeds"](x,groups)
        # A synthetic opposite orientation, with the three equivalent
        # ligands listed in a different cyclic order.
        other = start.reshape(-1,3).copy()
        r = other[[5,6,4]]-other[3]
        axis = r.mean(axis=0)
        axis /= np.linalg.norm(axis)
        other[4:] = other[3]+2*np.outer(r@axis,axis)-r
        other = other.ravel()
        inverse = np.diag(np.linspace(1., 2., x.size))
        restart = jobs["_rotor_restart"]
        new, metric = restart(start,groups,other,inverse)
        self.assertIsNotNone(metric)
        self.assertGreater(np.linalg.eigvalsh(metric)[0],0.)
        y, z = start.reshape(-1,3), new.reshape(-1,3)
        np.testing.assert_array_equal(y[:4],z[:4])
        # The seed is a rigid turn, including for a distorted pyramid.
        for v in (y,z):
            self.assertGreater(abs(np.linalg.det(v[4:]-v[3])),.5)
        distances = lambda v: np.sort(np.linalg.norm(v[3:,None]-v[None,3:],axis=2).ravel())
        np.testing.assert_allclose(distances(y),distances(z),rtol=0,atol=1.e-13)
        rot = np.array([[.6,0.,-.8],[0.,1.,0.],[.8,0.,.6]])
        t = np.kron(np.eye(len(x)),rot.T)
        shifted, transformed = restart(t@start+1.,groups,t@other+1.,t@inverse@t.T)
        np.testing.assert_allclose(shifted,t@new+1.,rtol=0,atol=1.e-13)
        np.testing.assert_allclose(transformed,t@metric@t.T,rtol=0,atol=1.e-13)
        for prop, hint in [(other+2.,inverse),(other,None),(other,inverse*np.nan)]:
            fallback, unused = restart(start,groups,prop,hint)
            self.assertIsNone(unused)
            np.testing.assert_array_equal(fallback,prop)


    @unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1","Windows RHF branch")
    def test_two_starts_one_budget(self):
        atoms = [dict(el=s,x=x,y=y,z=z) for s,(x,y,z) in zip("OHHNHHH",xyz.tolist())]
        q = dict(atoms=atoms,method="rhf",basis="sto-3g",cores=1,memoryMB=768,task="optfreq",
                 charge=0,multiplicity=1,pyscf=dict(convTol=1.e-11,optGradientTol=1.e-7,
                 optSteps=90,maxCycle=100,numericalHessian=False,
                 masses=[1.007825032 if a["el"]=="H" else 0 for a in atoms],
                 massSets=[[2.014101778 if a["el"]=="H" else 0 for a in atoms]]))
        with pyscf.lib.with_omp_threads(1), patch.dict(os.environ,AETHER_DIMER_TORSION="auto",
                AETHER_RHF_DIMER_OPT="auto",AETHER_OPT_METRIC="auto",AETHER_POLYHYDRIDE="auto"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(check(q,r),"")
        audit = r["execution"]["optimization"]
        search = audit["rotorSearch"]
        self.assertLessEqual(search["stepsUsed"],q["pyscf"]["optSteps"])
        self.assertEqual(r["energy"],min(c["energyHa"] for c in search["candidates"]))
        self.assertEqual(r["execution"]["scfCalls"],1+sum(c["scfEvaluations"] for c in search["candidates"]))
        for c in search["candidates"]:
            self.assertLessEqual(c["forceHaBohr"],1.e-7)
        # The two shapes receive the same tighter force goal.
        self.assertLessEqual(max(c["forceHaBohr"] for c in search["candidates"]),1.e-10)
        for spectrum in (r,r["massSeries"]["variants"][0]):
            self.assertEqual(len(spectrum["frequencies"]),15)
            self.assertGreater(min(spectrum["frequencies"]),0.)
        # Teller–Redlich product rule at a stationary, nonlinear geometry.
        # Use the output coordinates, not an expected frequency or a fit.
        end = np.array([[a[k] for k in "xyz"] for a in r["trajectory"][-1]["atoms"]])
        def residual(s):
            m = np.array(s["masses"])
            z = end-np.average(end,axis=0,weights=m)
            tensor = z.T@(m[:,None]*z)
            moments = np.linalg.eigvalsh(np.trace(tensor)*np.eye(3)-tensor)
            self.assertGreater(min(moments),0.)
            return (np.log(s["frequencies"]).sum()-.5*np.log(moments).sum()
                    +1.5*(np.log(m).sum()-np.log(m.sum())))
        self.assertLess(abs(np.expm1(residual(r)-residual(r["massSeries"]["variants"][0]))),1.e-5)
        for attr, value in (("selected",1-search["selected"]),("splitHa",0.),("stepsUsed",91)):
            bad = copy.deepcopy(r)
            bad["execution"]["optimization"]["rotorSearch"][attr] = value
            self.assertIn("torsion",check(q,bad))


if __name__=="__main__":
    unittest.main()
