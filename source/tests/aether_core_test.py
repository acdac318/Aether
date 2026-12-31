"""The shared core against PySCF, verb by verb and method by method.

    AETHER_CORE_LIBRARY="$PWD/work/core/libaether_core.so" python tests/aether_core_test.py
"""
import os, sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bridge"))
from unittest.mock import patch
import aether_core
native = unittest.skipUnless(os.environ.get("AETHER_CORE_LIBRARY"), "Set AETHER_CORE_LIBRARY to a trusted build")
from pyscf import ao2mo, dft, gto, mp, scf, tdscf
from aether_core import Core, accelerate, surface
from internal_opt import minimise

ETHANOL = """C -0.748 0.015 0.024; C 0.558 0.420 -0.278; O 1.293 -0.202 0.901; H -1.263 0.754 0.600; H -1.022 -0.920 0.470;
             H -1.160 -0.02 -0.98; H 0.68 1.48 -0.1; H 0.93 0.05 -1.22; H 2.12 0.18 0.75"""
WATER = "O 0 0 0.1; H 0 0.757 0.687; H 0.1 -0.757 0.587"
mole = lambda atom, basis, **kw: gto.M(atom=atom, basis=basis, verbose=0, **kw)

def reference(mf):
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-9
    mf.kernel(); return mf

class CoreBoundary(unittest.TestCase):
    def setUp(self):
        self.mol = mole(WATER, "sto-3g")

    def test_library_is_explicit(self):
        for path in ("", "relative.dll"):
            with patch.dict(os.environ, {"AETHER_CORE_LIBRARY": path}):
                aether_core._library.cache_clear()
                with self.assertRaises(RuntimeError):
                    Core(self.mol)

    def test_reject_unsupported_geometry_and_labels(self):
        with patch.object(aether_core, "_library", side_effect=AssertionError("unexpected FFI")):
            for kw in (dict(quantum=[0]), dict(quantum=[1,1]),
                       dict(quantum=[1], isotopes=["H", "D"]), dict(quantum=[1], isotopes=["T"]),
                       dict(quantum=[2], nuclear={0:[-1]}), dict(threads=-1),
                       dict(charges=[[1,2,3]]), dict(charges=[[1,2,3,float("nan")]])):
                with self.subTest(kw=kw), self.assertRaises(ValueError):
                    Core(self.mol, **kw)

    def test_wrong_input_cannot_reach_native_methods(self):
        m = self.mol
        with patch.object(aether_core, "_library") as library:
            c = Core(m)
            n = m.nao
            d = np.eye(n)
            for call in (lambda: c.transform(d), lambda: c.transform(d, d, d, d[:-1]),
                         lambda: c.xc("pbe", d, level=5), lambda: c.xc([1.], d),
                         lambda: c.xc("pbe", d[:-1]), lambda: c.jk(d * 1j),
                         lambda: c.gradient(d, d, d, j=[(d[:-1], 1)]),
                         lambda: c.gradient(d, d, d, ns=d), lambda: c.run("unknown"),
                         lambda: c.run("cis", roots=1, state=2),
                         lambda: c.run("pbe0", unrestricted=True), lambda: c.neo()):
                with self.assertRaises(ValueError):
                    call()
            for name in ("core_run", "core_neo", "core_gradient", "core_transform", "core_jk", "core_xc"):
                getattr(library.return_value, name).assert_not_called()


@native
class Verbs(unittest.TestCase):
    def test_integrals(self):
        for atom, basis in ((WATER, "def2-tzvp"), ("S 0 0 0; H 0 0.96 0.9; H 0.1 -0.96 0.9", "cc-pvdz")):
            m = mole(atom, basis); c = Core(m); one = c.one()
            np.testing.assert_allclose(c.eri(), m.intor("int2e", aosym="s8"), rtol=0, atol=1e-11)
            for a, b in ((one["s"], "int1e_ovlp"), (one["t"], "int1e_kin"), (one["v"], "int1e_nuc"), (one["r"], "int1e_r")):
                np.testing.assert_allclose(a, m.intor(b), rtol=0, atol=1e-11)

    def test_jk_of_any_matrix(self):
        m = mole(WATER, "def2-svp"); c = Core(m); d = np.random.default_rng(2).normal(size=(2, m.nao, m.nao))
        for store, tol in ((0., 1e-10), (1e-10, 1e-7), (-1., 1e-10)):
            c.store(store)
            for x in (d, d+d.transpose(0, 2, 1)):
                for a, b in zip(c.jk(x), scf.RHF(m).get_jk(m, x, hermi=0)):
                    np.testing.assert_allclose(a, b, rtol=0, atol=tol)

    def test_transform(self):
        m = mole(WATER, "6-31g*"); a = np.linalg.qr(np.random.default_rng(1).normal(size=(m.nao, m.nao)))[0]; b = [a[:, :3], a[:, 2:9], a[:, 5:6], a]
        np.testing.assert_allclose(Core(m).transform(*b), ao2mo.kernel(m, b, compact=False).reshape([x.shape[1] for x in b]), rtol=0, atol=1e-10)

    def test_density_functionals(self):
        m = mole(WATER, "def2-svp"); mf = dft.RKS(m); mf.grids.level = 2; mf.grids.build(); d = scf.RHF(m).run().make_rdm1()
        for name, xc in (("svwn", "slater,vwn5"), ("blyp", "blyp"), ("pbe", "pbe"), ("b3lyp", "b3lyp")):
            e, n, v = Core(m).xc(name, d, level=2); q, f, w = mf._numint.nr_rks(m, mf.grids, xc, d)
            self.assertAlmostEqual(e, f, delta=1e-9); self.assertAlmostEqual(n, q, delta=1e-9); np.testing.assert_allclose(v, w, rtol=0, atol=1e-8)

    def test_derivative_of_a_given_density(self):
        # The Hartree-Fock gradient assembled by hand from the general derivative
        m = mole(WATER, "cc-pvdz"); mf = reference(scf.RHF(m)); d = mf.make_rdm1(); o = mf.mo_occ > 0
        w = 2*(mf.mo_coeff[:, o]*mf.mo_energy[o])@mf.mo_coeff[:, o].T
        np.testing.assert_allclose(Core(m).gradient(d, d, w, j=[(d, 1)], k=[(d, .25)], tol=1e-12), mf.nuc_grad_method().kernel(), rtol=0, atol=1e-8)

@native
class Methods(unittest.TestCase):
    def compare(self, m, mf, method, tol_e=1e-9, tol_g=2e-7, **kw):
        reference(mf); g = mf.nuc_grad_method()
        if hasattr(g, "grid_response"): g.grid_response = True
        r = Core(m).run(method, conv=1e-9, tol=1e-12, **kw)
        self.assertAlmostEqual(r["e"], mf.e_tot, delta=tol_e); np.testing.assert_allclose(r["g"], g.kernel(), rtol=0, atol=tol_g)

    def test_hartree_fock(self):
        for basis in ("sto-3g", "6-31g", "def2-svp", "cc-pvdz"):
            m = mole(ETHANOL, basis); self.compare(m, scf.RHF(m), "hf")
        for atom, spin in (("O 0 0 0; O 0 0 1.21", 2), ("C 0 0 0; H 1.08 0 0.1; H -0.54 0.93 0; H -0.54 -0.93 0", 1)):
            m = mole(atom, "def2-svp", spin=spin); self.compare(m, scf.UHF(m), "hf")

    def test_kohn_sham(self):
        for method, xc in (("svwn", "slater,vwn5"), ("blyp", "blyp"), ("pbe", "pbe"), ("pbe0", "pbe0"), ("b3lyp", "b3lyp")):
            for start in (-1, 0):  # with and without the coarse starting grid
                m = mole(WATER, "def2-svp"); self.compare(m, dft.RKS(m, xc=xc), method, grid=3, start=start)

    def test_compressed_integrals(self):
        m = mole(ETHANOL, "def2-svp"); a = Core(m).run("hf"); c = Core(m).store(1e-3); b = c.run("hf")
        self.assertAlmostEqual(a["e"], b["e"], delta=1e-10); np.testing.assert_allclose(a["g"], b["g"], rtol=0, atol=2e-7); self.assertLess(c.bytes*5, a["bytes"])

    def test_mp2(self):
        m = mole(WATER, "6-31g*"); p = mp.MP2(reference(scf.RHF(m))); p.kernel(); r = Core(m).run("mp2", conv=1e-10, tol=1e-12)
        self.assertAlmostEqual(r["e"], p.e_tot, delta=2e-9); np.testing.assert_allclose(r["g"], p.nuc_grad_method().kernel(), rtol=0, atol=2e-7)

    def test_excited_states(self):
        m = mole(WATER, "6-31g*"); mf = reference(scf.RHF(m))
        for triplet in (False, True):
            t = tdscf.TDA(mf); t.singlet, t.nstates, t.conv_tol = not triplet, 4, 1e-10; t.kernel()
            r = Core(m).run("cis", roots=4, state=2, triplet=triplet, conv=1e-10, tol=1e-12)
            np.testing.assert_allclose(r["states"], t.e, rtol=0, atol=1e-6); np.testing.assert_allclose(r["g"], t.nuc_grad_method().kernel(state=2), rtol=0, atol=1e-6)

    def test_quantum_nuclei(self):
        m = mole(WATER, "6-31g*"); x, h = m.atom_coords(), 1e-3
        def neo(y, **kw): return Core(m.set_geom_(y, unit="Bohr", inplace=False), quantum=[1, 2], isotopes=["H", "D"]).neo(conv=1e-10, **kw)
        g = neo(x)["g"]
        for i, k in ((0, 2), (1, 1), (2, 2)):
            d = np.zeros_like(x); d[i, k] = h; e = [neo(x+s*d, gradient=False)["e"] for s in (-2, -1, 1, 2)]
            self.assertAlmostEqual(g[i, k], (e[0]-8*e[1]+8*e[2]-e[3])/(12*h), delta=1e-7)
        self.assertLess(abs(g.sum(0)).max(), 1e-9)

    def test_one_optimiser_for_every_surface(self):
        m = mole(WATER, "6-31g")
        for kw in (dict(), dict(method="mp2"), dict(method="cis", roots=2, state=1, triplet=True), dict(quantum=[1], isotopes=["H"])):
            f = surface(m, conv=1e-8, tol=1e-10, **kw); x, e, g, trace, ok = minimise(["O", "H", "H"], m.atom_coords(), f, gmax=1e-4)
            self.assertTrue(ok, kw); self.assertLess(len(trace), 40)

    def test_existing_pyscf_code_on_the_core(self):
        m = mole(WATER, "6-31g*"); a, b = reference(scf.RHF(m)), reference(accelerate(scf.RHF(m)))
        self.assertAlmostEqual(a.e_tot, b.e_tot, delta=1e-10)
        for x, y in ((tdscf.TDA(a), tdscf.TDA(b)), (tdscf.TDHF(a), tdscf.TDHF(b))):
            x.kernel(); y.kernel(); np.testing.assert_allclose(x.e, y.e, rtol=0, atol=1e-6)

if __name__ == "__main__":
    unittest.main(verbosity=2)
