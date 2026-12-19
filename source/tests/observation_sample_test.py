"""Local synthetic mixture tests and a parity check against the actual reduced solver."""
from copy import deepcopy
import json
import math
import os
from pathlib import Path
import shutil
import sys
import unittest

for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"bridge"))
import observation_sample as sample


def model(q, scale=1):
    states=[dict(energyEV=4.,sigmaEV=.2,dipole=d,strength=f)
            for d,f in (([1,0,0],q),([0,1,0],1-q))]
    return dict(source="synthetic",states=states,endFs=15,
                crossSectionCm2=[[250,scale*1e-20],[400,scale*1e-20]])


def known(job):
    # Equal-frequency lines. Only the x-polarized transition gives product.
    x,y=[t["strength"] for t in job["model"]["states"]]
    return dict(converged=True, rows=[{"nm":nm, "yield":x/(x+y),"unit":"X/absorbed photon"}
                                     for nm in job["light"]["wavelengthsNm"]])


class Sample(unittest.TestCase):
    def setUp(self):
        self.req=dict(job=dict(kind="quantumObservation",observe="X",
                               sample=dict(temperature=300,phase="gas",concentrationM=.1),
                               light=dict(wavelengthsNm=[300,320],photonFlux=100,durationS=1),
                               instrument=dict(efficiency=.4,pathCm=1,areaCm2=1,background=5)),
                      components=[dict(name="H",fraction=.5,model=model(0)),
                                  dict(name="D",fraction=.5,model=model(1,3))])

    def test_attenuate_once(self):
        result=sample.calculate(self.req,known)
        row=result["rows"][0]
        self.assertAlmostEqual(row["yield"],.75)
        np.testing.assert_allclose(row["absorptionWeights"],[.25,.75])
        self.assertAlmostEqual(row["absorbedFraction"],1-math.exp(-.1*2*6.02214076))
        self.assertAlmostEqual(row["expectedCounts"],5+.4*.75*100*row["absorbedFraction"])

    def test_polarization(self):
        self.req["orientations"]=[dict(polarization=[1,0,0],weight=2),
                                  dict(polarization=[0,1,0],weight=1)]
        r=sample.calculate(self.req,known)["rows"][0]
        self.assertAlmostEqual(r["yield"],6/7)
        self.req["orientations"]=[dict(polarization=[0,0,1],weight=1)]
        with self.assertRaisesRegex(ValueError,"No absorption"):
            sample.calculate(self.req,known)

    def test_temperature_and_covariance(self):
        levels=[dict(name="ground",J=0,model=model(0)),dict(name="hot",J=1,
                energyEV=math.log(3)*sample._KB*300,model=model(1))]
        self.req["components"]=[dict(name="A",fraction=1.,levels=levels)]
        cov=[[4.,-.005],[-.005,.0001]]
        self.req["uncertainty"]=dict(parameters=["sample.temperature","sample.concentrationM"],
                                     covariance=cov,returnCovariance=True)
        result=sample.calculate(self.req,known)
        self.assertAlmostEqual(result["populations"][1]["population"],.5)
        stats=result["uncertainty"]["outputs"]["expectedCounts"]
        tau=.1*6.02214076
        jac=np.array([40*(1-math.exp(-tau))*math.log(3)/(4*300),20*6.02214076*math.exp(-tau)])
        np.testing.assert_allclose(stats["jacobian"][0],jac,rtol=1e-9)
        np.testing.assert_allclose(stats["covariance"],jac@cov@jac,rtol=1e-9)
        self.assertAlmostEqual(stats["sigma"][0],math.sqrt(jac@cov@jac))

    def test_stable_population_and_reuse(self):
        self.req["components"]=[dict(name="A",fraction=1.,model=model(.6),
                                levels=[dict(name="low",energyEV=-1e4),dict(name="high",energyEV=1e4)])]
        self.req["uncertainty"]=dict(parameters=["light.photonFlux"],sigma=[2])
        result=sample.calculate(self.req,known)
        self.assertEqual(result["populations"][0]["population"],1)
        self.assertEqual(result["runnerCalls"],1)
        self.assertAlmostEqual(result["uncertainty"]["outputs"]["photons"]["sigma"][0],
                               2*result["rows"][0]["absorbedFraction"])

    def test_reject_invalid(self):
        for cov in ([[1,2],[2,1]],[[1,0],[.1,1]],[[1,1],[1,0]]):
            with self.assertRaises(ValueError):
                sample.calculate(dict(self.req,uncertainty=dict(parameters=["sample.temperature",
                    "sample.concentrationM"],covariance=cov)),known)
        with self.assertRaisesRegex(ValueError,"reduced"):
            sample.calculate(dict(self.req,job=dict(self.req["job"],engine="ensemble")),known)
        for change in (dict(fraction=.1),dict(model=dict(model(1),endFs=20)),
                       dict(model=dict(model(1),crossSectionCm2=[[310,1],[350,2]]))):
            invalid=deepcopy(self.req)
            invalid["components"][0].update(change)
            with self.assertRaises(ValueError):
                sample.calculate(invalid,known)

    @unittest.skipUnless(shutil.which("node"),"Node.js required for the reduced calculation")
    def test_actual_reduced_solver(self):
        import quantum_observation as qo
        job=json.loads((ROOT/"examples/quantum-observation.json").read_bytes())
        result=qo.calculate(job)
        runs=qo.calculate(dict(kind="quantumObservation",engine="ensemble",
                     request=dict(job=job,components=[dict(name="a",fraction=.4),dict(name="b",fraction=.6)])))
        self.assertTrue(result["converged"] and runs["converged"])
        self.assertEqual(runs["runnerCalls"],1)
        for field in ("yield","expectedCounts","photons","absorbedFraction"):
            np.testing.assert_allclose([r[field] for r in runs["rows"]],
                                       [r[field] for r in result["rows"]],rtol=1e-13)

    def test_mirror(self):
        source=ROOT/"bridge/observation_sample.py"
        mirror=ROOT/"python/src/aether_research"/source.name
        if mirror.is_file():
            self.assertEqual(source.read_bytes(),mirror.read_bytes())
        else:
            config=(ROOT.parent/"pyproject.toml").read_text(encoding="utf-8")
            self.assertIn('aether_research = "source/bridge"',config)
            self.assertTrue(source.is_file())


if __name__=="__main__":
    unittest.main()
