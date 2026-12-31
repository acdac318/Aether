"""A Gamma stress stencil may use its final paired gradient as a starting point."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

neo = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge/periodic_neo.py"))


def job():
    return dict(kind="periodicNEO", cores=1, sites=[2], toleranceHa=1e-9,
                fftMesh=[55]*3, gradient=True, maxCycles=80,
                exponents=[2,4,8,16,32,64,128], memoryMB=1536,
                bands=dict(atoms=[dict(el="Li", x=0., y=0., z=0.),
                                  dict(el="H", x=2.080335, y=.018855, z=.00838)],
                           mesh=[1]*3, cell=[[.02652,2.02572,2.0298],[2.03388,-.00204,2.05836],
                                             [2.04408,2.06448,-.01224]],
                           basis="gth-szv", precision=1e-5),
                optimization=dict(isotope="H", atoms=[1,2], tolerance=1e-6, stressStep=.001))


class GammaCenter(unittest.TestCase):
    def test_center_scope(self):
        ns = neo["calculate"].__globals__
        def stub(p, b, solve, bohr):
            return {"enabled": "gammaSamples" in solve.keywords["strain_seed"]}
        def load(name):
            if name == "periodic_gradient.py":
                return dict(neo["_gamma_module"](name), optimize=stub)
            return neo["_gamma_module"](name)
        with patch.dict(os.environ, AETHER_STRAIN_SEED="auto", AETHER_STRAIN_ISOTOPE="auto",
                        AETHER_STRAIN_SECANTS="auto", AETHER_GAMMA_CENTER="auto"), \
             patch.dict(ns, _gamma_module=load):
            self.assertTrue(ns["calculate"](job())["enabled"])
            for key, val in (("toleranceHa", 1e-11), ("radialMode", "dense"),
                             ("gammaKernel", "reference"), ("maxCycles", 25)):
                self.assertFalse(ns["calculate"](dict(job(), **{key:val}))["enabled"])
            with patch.dict(os.environ, AETHER_GAMMA_CENTER="off"):
                self.assertFalse(ns["calculate"](job())["enabled"])

    @unittest.skipUnless(os.getenv("AETHER_NEO_GRADIENT"), "Periodic solver")
    def test_no_approximate_final_state_or_stale_center(self):
        from pyscf import lib
        solve = neo["_solve"]
        p,b = neo["validate"](job())
        p.update(optimization=None, aoMode="reciprocal")
        cache = dict(gammaSamples=[], stencil=[], secants={}, starts=0, retries=0, extraCycles=0)
        with lib.with_omp_threads(1):
            solve(p,b,strain_seed=cache)
            self.assertEqual(cache["starts"], 0)
            self.assertEqual(cache["gammaCenter"][1].shape, (4,1,3,3))
            for stretch in (.999, 1.001, .9995):
                scaled = copy.deepcopy(b)
                scaled["cell"] = (np.asarray(b["cell"]) @ np.diag([stretch,1.,1.])).tolist()
                for atom in scaled["atoms"]:
                    atom["x"] *= stretch
                q = dict(p,gradient=False,bands=scaled)
                cold = solve(q,scaled)
                warm = solve(q,scaled,strain_seed=cache)
                for key in ("clamped","H","D"):
                    self.assertLessEqual(warm[key]["trace"][-1]["residualHa"],1e-10)
                    self.assertLess(abs(cold[key]["energyHa"]-warm[key]["energyHa"]),1e-11)
                    self.assertLess(abs(cold[key]["electrons"]-warm[key]["electrons"]),1e-10)
            self.assertEqual(cache["reflected"],1)
            self.assertEqual(cache["interpolated"],1)
            self.assertEqual(cache["isotopeStarts"],dict(H=3,D=3))
            solve(p,b,strain_seed=cache,trial_isotope="H")
            self.assertNotIn("gammaCenter",cache)
            self.assertFalse(cache["gammaSamples"])
            self.assertEqual(cache["starts"],3)


if __name__=="__main__":
    unittest.main()
