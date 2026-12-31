"""Transport only starting Fock matrices for strained complex Bloch cells."""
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
                kineticLattice="overlap", fftMesh=[55]*3, gradient=True, maxCycles=80,
                exponents=[2,4,8,16,32,64,128], memoryMB=1536,
                bands=dict(atoms=[dict(el="Li", x=.01, y=.01, z=0.), dict(el="H", x=2.11, y=.05, z=-.02)],
                           mesh=[1,3,1], cell=[[.03,2.02,2.03],[2.04,-.002,2.06],[2.04,2.06,-.012]],
                           basis="gth-szv", precision=1e-5),
                optimization=dict(isotope="H", atoms=[2], tolerance=1e-6, stressStep=.001))


class BlochStrain(unittest.TestCase):
    def test_complex_frame_and_indirect_gap(self):
        guess = neo["_strain_guess"]
        x = np.array([np.eye(2), np.array([[1, 1j], [1j, 1]])/np.sqrt(2)])
        h = np.array([np.diag([0.,1.])]*2)
        f = np.array([[[0.,.03j],[-.03j,.04]]]*2)
        adj = x.conj().swapaxes(-1,-2)
        got = guess((h,f), x, adj@h@x, 1)
        np.testing.assert_allclose(got, adj@(h+f)@x, rtol=0, atol=1e-14)
        np.testing.assert_allclose(got, got.conj().swapaxes(-1,-2), rtol=0, atol=1e-14)
        self.assertIsNone(guess((h,f), x, adj@h@x+.2, 1))
        h[1] += 2*np.eye(2)
        self.assertIsNone(guess((h,f), x, adj@h@x, 1))

    def test_stencil_uses_actual_cell(self):
        predict = neo["_bloch_predict"]
        c = np.eye(3)
        d = np.diag([0.,.001,0.])
        z = np.array([1.+1j,2.-3j])
        p = np.array([.3j,.5])
        s = np.array([.1-.04j,.01])
        center = c,z
        samples = [(c-d,z-p+s),(c+d,z+p+s)]
        counts = {}
        np.testing.assert_allclose(predict(center, samples[:1], c+d, counts), z+p-s)
        for a in (-.5,.5):
            np.testing.assert_allclose(predict(center, samples[::-1], c+a*d, counts), z+a*p+a*a*s)
        self.assertEqual(counts, dict(reflected=1, interpolated=2))
        np.testing.assert_array_equal(predict(center, samples, c+np.diag([.001,0.,0.])), z)

    def test_reordered_sites(self):
        eligible = neo["_bloch_stress"]
        q = job()
        q["bands"]["atoms"].reverse()
        q["sites"] = q["optimization"]["atoms"] = [1]
        p,b = neo["validate"](q)
        with patch.dict(os.environ, AETHER_BLOCH_STRAIN="auto"):
            self.assertTrue(eligible(p,b))
            for sites in ([2],[1,2],[]):
                self.assertFalse(eligible(dict(p,sites=sites),b))
            unknown=copy.deepcopy(b)
            unknown["atoms"][1]["el"]="Na"
            self.assertFalse(eligible(p,unknown))
            self.assertFalse(eligible(p,dict(b,mesh=[1,1,1])))
            self.assertFalse(eligible(dict(p,epc="epc17-2"),b))
        with patch.dict(os.environ, AETHER_BLOCH_STRAIN="off"):
            self.assertFalse(eligible(p,b))

    def test_scope(self):
        eligible = neo["_bloch_stress"]
        p,b = neo["validate"](job())
        with patch.dict(os.environ, AETHER_BLOCH_STRAIN="auto"):
            self.assertTrue(eligible(p,b))
            for key,value in [("toleranceHa",1e-11),("radialMode","dense"),("cores",2)]:
                self.assertFalse(eligible(dict(p,**{key:value}),b))
            self.assertFalse(eligible(dict(p,optimization=dict(p["optimization"],stressStep=1e-5)),b))
            self.assertFalse(eligible(p,dict(b,mesh=[1]*3)))
            p.pop("kineticLattice")
            self.assertFalse(eligible(p,b))

    @unittest.skipUnless(os.getenv("AETHER_NEO_GRADIENT"),"Periodic solver")
    def test_no_mass_leak_or_seed_on_unmatched_k(self):
        from pyscf import lib
        p,b = neo["validate"](job())
        cache = dict(bloch=[],stencil=[],starts=0,retries=0,extraCycles=0)
        solve = neo["_solve"]
        with lib.with_omp_threads(1):
            solve(dict(p,optimization=None),b,strain_seed=cache)
            self.assertEqual(cache["starts"],0)
            scaled = copy.deepcopy(b)
            scaled["cell"] = (np.asarray(b["cell"]) @ np.diag([.999,1.,1.])).tolist()
            for atom in scaled["atoms"]:
                atom["x"] *= .999
            q = dict(p,gradient=False,optimization=None,aoMode="reciprocal",bands=scaled)
            cold = solve(q,scaled)
            warm = solve(q,scaled,strain_seed=cache)
            self.assertEqual(cache["isotopeStarts"],dict(H=1,D=1))
            self.assertEqual(warm["acceleration"]["isotopeSeedHits"],0)
            cache["kpoints"][1,1] *= -1
            missed = solve(q,scaled,strain_seed=cache)
            self.assertEqual(cache["starts"],1)
        for key in ("clamped","H","D"):
            self.assertEqual(missed[key],cold[key])
            self.assertLessEqual(warm[key]["trace"][-1]["residualHa"],1e-10)
            self.assertLess(abs(cold[key]["energyHa"]-warm[key]["energyHa"]),1e-11)
            self.assertLess(abs(warm[key]["electrons"]-cold[key]["electrons"]),1e-10)


if __name__ == "__main__":
    unittest.main()
