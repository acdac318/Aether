"""Bloch strain work arrays. Changes of geometry and field must stay isolated."""
from pathlib import Path
import copy
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf.dft import libxc

base = runpy.run_path(str(Path(__file__).with_name('periodic_bloch_strain_test.py')))
neo = base['neo']
native = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/desktop_native.py'))


class StrainWork(unittest.TestCase):
    def setUp(self):
        binder = native["vwn_functions"]
        with patch.dict(os.environ, AETHER_RUST="1"), patch.dict(
                binder.__globals__, kernel_library=lambda: None, target=lambda: "x86_64-pc-windows-msvc"):
            self.vwn = binder(libxc.eval_xc,(None,"1"))
        self.assertTrue(self.vwn.dense_hartree)

    def test_dense_potential_and_full_dot(self):
        rng = np.random.default_rng(300)
        for n in (16385,32768,55**3):
            r = np.exp(rng.uniform(-30.,12.,size=n))
            orig = r.copy()
            r.setflags(write=False)
            h = rng.normal(size=n)
            exc, vxc = self.vwn(r)
            potential = h+vxc
            work = .5*h+exc
            energy = np.dot(work,r)
            got, en = self.vwn(r,hartree=h)
            self.assertEqual(energy,en)
            for x,y in ((work,h),(potential,got),(r,orig)):
                np.testing.assert_array_equal(x,y)
            self.assertFalse(np.shares_memory(h,got))

    def test_decline_before_writing(self):
        n = 32771
        r = np.full(n,.23)
        h = np.arange(n,dtype=float)
        for z in (0.,1.e-15,2.e-15,np.nextafter(2.e-15,1.),np.nan,np.inf,-np.inf,1.e7):
            r[-1] = z
            before = h.copy()
            self.assertIsNone(self.vwn(r,hartree=h))
            np.testing.assert_array_equal(h,before)
        r[-1] = .23
        blocked = h.copy()
        blocked.setflags(write=False)
        for bad in (r,h[:-1],h[::-1],h.astype(np.float32),blocked):
            before = bad.copy()
            self.assertIsNone(self.vwn(r,hartree=bad))
            np.testing.assert_array_equal(bad,before)
        with patch.dict(os.environ,AETHER_RUST_XC="off"):
            self.assertIsNone(neo["_lda_fields"](r,libxc.eval_xc,hartree=h))

    def test_refill_all_rows(self):
        cls = neo["_BlochPairs"]
        rng = np.random.default_rng(300)
        n = 8192+11
        kw = np.array([1./3.,2./3.])
        buf = np.full((18,n),np.nan)
        for imag in (1.e-12,0.,0.,-.01):
            ao = rng.normal(size=(2,n,3))+1j*rng.normal(size=(2,n,3))
            ao[0].imag *= imag
            ref = cls(ao,kw,lambda: None,real_gamma=True)
            got = cls(ao,kw,lambda: None,real_gamma=True,storage=buf)
            self.assertTrue(np.shares_memory(got.rows,buf))
            np.testing.assert_array_equal(ref.rows,got.rows)
            np.testing.assert_array_equal(ref.bound,got.bound)
        for bad in (buf[:,:-1],buf[:,::-1],buf.astype(np.float32)):
            x = cls(ao,kw,lambda: None,storage=bad)
            self.assertFalse(np.shares_memory(x.rows,bad))

    @unittest.skipUnless(os.getenv("AETHER_NEO_GRADIENT"),"Periodic solver")
    def test_two_strains_reuse_storage_without_reusing_state(self):
        import pyscf
        if pyscf.__version__ != "2.15.1":
            self.skipTest("Guarded strain route")
        p,b = neo["validate"](base["job"]())
        solve = neo["_solve"]
        seed = dict(bloch=[],stencil=[],starts=0,retries=0,extraCycles=0)
        with pyscf.lib.with_omp_threads(1), patch.dict(os.environ,AETHER_BLOCH_ROW_BUFFERS="auto"):
            solve(dict(p,optimization=None),b,strain_seed=seed)
            plain = copy.deepcopy(seed)
            for sign in (1,-1):
                cell = copy.deepcopy(b)
                scale = 1.+sign*.001
                cell["cell"] = (np.asarray(b["cell"]) @ np.diag([scale,1.,1.])).tolist()
                for atom in cell["atoms"]:
                    atom["x"] *= scale
                q = dict(p,gradient=False,optimization=None,aoMode="reciprocal",bands=cell)
                with patch.dict(os.environ,AETHER_STRAIN_WORK="off"):
                    ref = solve(q,cell,strain_seed=plain)
                self.assertNotIn("pairStorage",plain)
                with patch.dict(os.environ,AETHER_STRAIN_WORK="auto"):
                    new = solve(q,cell,strain_seed=seed)
                if sign>0:
                    first = seed["pairStorage"]
                    first.fill(np.nan)
                else:
                    self.assertTrue(np.shares_memory(first,seed["pairStorage"]))
                for state in ("clamped","H","D"):
                    self.assertEqual(new[state],ref[state])


if __name__ == "__main__":
    unittest.main()
