"""Check the rotation chart and the original full Cartesian stopping criterion."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
validate = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


class RotationChart(unittest.TestCase):
    def setUp(self):
        self.x = np.array([.11,.29,.31, 1.8,.1,.2, -.32,1.66,.7])
        self.metric = np.eye(self.x.size)
        self.chart = jobs["_rotation_chart"](self.x,self.metric)

    def test_rotation_pullback(self):
        h, move = self.chart
        self.assertGreater(np.linalg.eigvalsh(h).min(),0.)
        rng = np.random.default_rng(81)
        g = rng.normal(size=len(h))
        for t in (0.,1.e-8,.002):
            q = rng.normal(size=len(h))*.025
            q[:3] = t*np.array([1.,-.8,.7])
            x, derivative = move(q)
            # A linear function with a known, nonzero torque and translation.
            diff = np.eye(len(h))*1.e-7
            numerical = [(move(q+u)[0]-move(q-u)[0])@g/2.e-7 for u in diff]
            np.testing.assert_allclose(derivative(g),numerical,atol=2.e-8,rtol=1.e-9)
        np.testing.assert_array_equal(move(np.zeros_like(self.x))[0],self.x)
        self.assertIsNone(move(np.ones_like(self.x)))
        line = np.arange(9,dtype=float)
        self.assertIsNone(jobs["_rotation_chart"](line,self.metric))

    def test_rotation_residual_is_retained(self):
        r = self.x.reshape(-1,3)
        g = np.cross([.0001,.0002,.0003],r-r.mean(0)).ravel()
        audit = jobs["_grid_torque"](self.x,g)
        self.assertAlmostEqual(audit["maxRotationHaBohr"],abs(g).max(),places=14)
        # A tiny chart derivative alone may not replace an actual force test.
        state = dict(x=self.x.copy(),grad=g.copy())
        def evaluate(x):
            state.update(x=x, grad=g)
            return 1., g
        def rejected(value, q, **kwargs):
            value(q + np.eye(9)[4]*.05)
            value(q + np.eye(9)[0])
        with patch("scipy.optimize.minimize",rejected):
            x, trials = jobs["_rotation_relax"](self.x,state,evaluate,self.fail,self.chart,5,1.e-7)
        self.assertEqual(trials,1)
        np.testing.assert_array_equal(state["x"],self.x)
        np.testing.assert_array_equal(state["grad"],g)
        np.testing.assert_array_equal(x,self.x)

    @unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0",
                         "qualified grid-response worker")
    def test_strict_water(self):
        q = dict(task="optfreq",method="b3lyp",basis="6-31g",multiplicity=1,charge=0,
                 cores=1,memoryMB=768,atoms=[dict(el="O",x=0.,y=0.,z=0.),
                     dict(el="H",x=.015,y=.678,z=.681),dict(el="H",x=-.035,y=-.879,z=.497)],
                 pyscf=dict(optSteps=70,convTol=1.e-12,optGradientTol=3.e-7,grid=2,
                            masses=[0.,1.00782503223,1.00782503223],
                            massSets=[[0.,2.01410177812,2.01410177812]]))
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC="auto",
                AETHER_GRID_ROTATION="on", AETHER_OPT_SPECTRUM="on"):
            r = jobs["run"](q,verbose=0)
        self.assertEqual(validate(q,r),"")
        audit = r["execution"]["optimization"]
        self.assertEqual(audit["coordinates"],"rotation-cartesian")
        self.assertGreater(audit["initialGridTorque"]["maxRotationHaBohr"],3.e-7)
        self.assertLess(audit["finalGridTorque"]["maxRotationHaBohr"],3.e-7)
        self.assertLessEqual(r["maxGradientHaBohr"],3.e-7)
        self.assertEqual(audit["evaluations"],r["execution"]["scfCalls"])
        self.assertLess(abs(r["energy"]+76.3861181559),1.e-9)
        self.assertEqual(r["spinSquare"],0.)
        self.assertGreater(min(r["frequencies"]),0.)
        self.assertLess(r["massSeries"]["variants"][0]["deltaZpeCm"],0.)
