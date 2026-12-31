"""Fitted core against PySCF. Run: python tests/fitted_core_test.py -v   (AETHER_FITTED=off tests the numpy route)"""
import os, sys, unittest
from pathlib import Path
from unittest import mock
os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bridge"))
import numpy as np
from pyscf import dft, gto, mp, scf
import fitted
from fitted import core, correlated, native
from fitted.response import Response
from fitted.vibration import differences, hessian

WATER = "O 0 0 .1173; H 0 .7572 -.4692; H 0 -.7572 -.4692"
FORMALDEHYDE = "C 0 0 -.529; O 0 .02 .676; H .1 .937 -1.113; H 0 -.937 -1.113"

def solver(atom, method, basis="def2-svp", charge=0, spin=0, level=2):
    mol = gto.M(atom=atom, basis=basis, charge=charge, spin=spin, verbose=0)
    if method == "hf":
        return scf.UHF(mol) if spin else scf.RHF(mol)
    m = dft.UKS(mol, xc=method) if spin else dft.RKS(mol, xc=method)
    m.grids.level = level
    return m

def reference(m):
    m.conv_tol = 1e-11
    m.kernel()
    return m

class Energies(unittest.TestCase):
    def test_against_conventional_integrals(self):
        for method, charge, spin, basis in (("hf", 0, 0, "cc-pvtz"), ("hf", 1, 1, "def2-svp"), ("pbe0", 0, 0, "def2-tzvp"), ("b3lyp", 1, 1, "6-31g*"), ("tpss", 0, 0, "def2-svp"), ("m062x", 0, 0, "def2-svp"), ("camb3lyp", 0, 0, "def2-svp"), ("lda,vwn", 0, 0, "def2-svp")):
            with self.subTest(method=method, spin=spin):
                a, b = reference(solver(FORMALDEHYDE, method, basis, charge, spin)), solver(FORMALDEHYDE, method, basis, charge, spin)
                self.assertTrue(core.supported(b))
                fitted.solve(b)
                self.assertLess(abs(a.e_tot-b.e_tot), 1.5e-5)
                homo = lambda m: np.max(np.asarray(m.mo_energy)[np.asarray(m.mo_occ) > 0])
                self.assertLess(abs(homo(a)-homo(b)), 2e-5)

    def test_small_set_equals_pyscf_density_fitting(self):
        for method in ("hf", "pbe0"):
            a, b = solver(FORMALDEHYDE, method).density_fit(auxbasis="def2-universal-jkfit"), solver(FORMALDEHYDE, method)
            reference(a); fitted.solve(b, tight=False, tol=1e-7)
            self.assertLess(abs(a.e_tot-b.e_tot), 3e-7)

    def test_single_precision_tensor(self):
        a, b = solver(FORMALDEHYDE, "hf"), solver(FORMALDEHYDE, "hf")
        fitted.solve(a); b.mol.max_memory = 1
        _, field = fitted.solve(b)
        self.assertEqual(field.coul.b.dtype, np.float32)
        self.assertLess(abs(a.e_tot-b.e_tot), 1e-7)

    def test_mp2(self):
        for spin in (0, 1):
            a, b = reference(solver(FORMALDEHYDE, "hf", "cc-pvdz", spin, spin)), solver(FORMALDEHYDE, "hf", "cc-pvdz", spin, spin)
            correlated.settle(b)
            self.assertLess(abs(mp.MP2(a, frozen=2).run().e_corr-correlated.mp2(b, 2)[0]), 1e-5)

class Derivatives(unittest.TestCase):
    def test_gradients(self):
        for method, charge, spin in (("hf", 0, 0), ("hf", 1, 1), ("pbe0", 0, 0), ("pbe", 1, 1), ("tpss", 0, 0), ("camb3lyp", 0, 0)):
            with self.subTest(method=method, spin=spin):
                a = solver(FORMALDEHYDE, method, charge=charge, spin=spin).density_fit(auxbasis="def2-universal-jkfit"); reference(a)
                g = a.nuc_grad_method(); g.auxbasis_response = True; g.grid_response = True
                b = solver(FORMALDEHYDE, method, charge=charge, spin=spin); _, f = fitted.solve(b, tight=False, tol=1e-7)
                self.assertLess(np.abs(fitted.gradient(b, f)-g.kernel()).max(), 1e-5)

    def test_meta_gga_gradients_follow_their_energy(self):
        """A correction taken once on the fine grid is not enough for these functionals."""
        step = 2e-3
        for method, charge, spin in (("m06l", 0, 0), ("m062x", 0, 0), ("m06l", 1, 1)):
            with self.subTest(method=method, spin=spin):
                b = solver(FORMALDEHYDE, method, charge=charge, spin=spin, level=3); x = b.mol.atom_coords()
                energies = []
                for s in (step, -step):
                    moved = x.copy(); moved[0, 2] += s
                    m = solver([[b.mol.atom_symbol(i), r] for i, r in enumerate(moved*0.52917721092)], method, charge=charge, spin=spin, level=3)
                    fitted.solve(m, tol=1e-7); energies.append(m.e_tot)
                _, f = fitted.solve(b)
                self.assertLess(abs(fitted.gradient(b, f, "accurate")[0, 2]-(energies[0]-energies[1])/(2*step)), 1e-5)

    def test_hessians(self):
        for method, charge, spin in (("hf", 0, 0), ("hf", 1, 1), ("pbe0", 0, 0), ("pbe", 1, 1)):
            with self.subTest(method=method, spin=spin):
                a = solver(WATER, method, charge=charge, spin=spin, level=3).density_fit(auxbasis="def2-universal-jkfit"); reference(a)
                h = a.Hessian(); h.auxbasis_response = 2
                b = solver(WATER, method, charge=charge, spin=spin, level=3); _, f = fitted.solve(b, tight=False, tol=1e-7)
                self.assertLess(np.abs(hessian(b, f, level=3, matrix=3)-h.kernel()).max(), 1e-4 if spin and method != "hf" else 1e-5)

    def test_hessian_from_gradients(self):
        b = solver(WATER, "hf"); _, f = fitted.solve(b, tight=False, tol=1e-7)
        self.assertLess(np.abs(hessian(b, f)-differences(b)).max(), 3e-5)

    def test_optimisation(self):
        for method in ("hf", "pbe0", "m06l"):
            m, e, g, surface, path = fitted.optimise(solver(FORMALDEHYDE, method, level=3))
            check = solver([[m.mol.atom_symbol(i), r] for i, r in enumerate(m.mol.atom_coords(unit="Angstrom"))], method, level=3); reference(check)
            d = check.nuc_grad_method(); d.grid_response = True
            self.assertLess(np.abs(core.inner(check.mol.atom_coords(), d.kernel())).max(), 5e-5)
            self.assertLess(abs(check.e_tot-e), 1.5e-5)
            self.assertLessEqual(surface.checks, 3)

class Excitations(unittest.TestCase):
    def test_singlets(self):
        for method, spin in (("hf", 0), ("pbe0", 0), ("pbe", 0), ("camb3lyp", 0), ("pbe0", 1)):
            a, b = reference(solver(FORMALDEHYDE, method, charge=spin, spin=spin)), solver(FORMALDEHYDE, method, charge=spin, spin=spin)
            _, f = fitted.solve(b)
            for tda in (True, False):
                with self.subTest(method=method, spin=spin, tda=tda):
                    t = a.TDA() if tda else a.TDHF() if method == "hf" else a.TDDFT(); t.nstates = 3; t.kernel()
                    r = Response(b, f).excite(3, tda)
                    self.assertLess(np.abs(r["energy"]-t.e*27.211386245988).max(), 2e-3)
                    self.assertLess(np.abs(r["strength"]-t.oscillator_strength()).max(), 2e-3)

@unittest.skipUnless(native.LIB, "native kernels not built")
class Kernels(unittest.TestCase):
    def test_against_libcint(self):
        from pyscf import df
        mol = gto.M(atom=FORMALDEHYDE, basis="cc-pvtz", verbose=0); aux = core.auxiliary(mol, "accurate")
        k = native.Kernels(mol, aux); i, j = np.tril_indices(mol.nao)
        a, b, r = k.integrals(k.pairs(i, j))
        ref = df.incore.aux_e2(mol, aux, "int3c2e", aosym="s1")
        self.assertLess(np.abs(r-ref[a, b]).max(), 1e-11)
        x = np.random.default_rng(1).normal(size=(500, 3))*3
        for d in range(4):
            at, v = k.values(x, d); full = np.zeros((len(v), mol.nao, 500)); full[:, at] = v
            self.assertLess(np.abs(full-mol.eval_gto(f"GTOval_sph_deriv{d}", x).reshape(len(v), 500, -1).transpose(0, 2, 1)).max(), 1e-9)

class Jobs(unittest.TestCase):
    """The same request on both integral routes of bridge/jobs.py."""
    @classmethod
    def setUpClass(cls):
        import runpy
        cls.run_job = staticmethod(runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge/jobs.py"))["run"])

    def both(self, method="rhf", task="sp", basis="def2-svp", atoms=WATER, charge=0, multiplicity=1, **options):
        rows = [r.split() for r in atoms.split(";")]
        spec = dict(method=method, task=task, basis=basis, charge=charge, multiplicity=multiplicity, cores=2, memoryMB=2048,
                    atoms=[dict(el=r[0], **dict(zip("xyz", map(float, r[1:])))) for r in rows])
        return [self.run_job(dict(spec, pyscf=dict(options, integrals=i)), verbose=0) for i in ("conventional", "fitted")]

    def test_single_points(self):
        for method, options in (("rhf", {}), ("pbe0", dict(analyticGradient=True)), ("mp2", dict(frozen=1)), ("scs-mp2", dict(frozen=1))):
            with self.subTest(method=method):
                a, b = self.both(method, **options)
                self.assertEqual((a["electronicSettings"]["integrals"], b["electronicSettings"]["integrals"]), ("conventional", "fitted"))
                self.assertLess(abs(a["energy"]-b["energy"]), 1.5e-5)
                np.testing.assert_allclose(b["dipole"], a["dipole"], atol=5e-4)
                np.testing.assert_allclose(b["charges"], a["charges"], atol=5e-4)
                if "gradientHaBohr" in a:
                    np.testing.assert_allclose(b["gradientHaBohr"], a["gradientHaBohr"], atol=3e-5)
                if "diagnostics" in a:
                    for k, v in a["diagnostics"].items():
                        self.assertAlmostEqual(b["diagnostics"][k], v, places=4)

    def test_optimization_and_frequencies(self):
        a, b = self.both("pbe0", "optfreq")
        self.assertLess(abs(a["energy"]-b["energy"]), 1.5e-5)
        self.assertLess(b["maxGradientHaBohr"], 3e-5)
        np.testing.assert_allclose(b["frequencies"], a["frequencies"], atol=3.)
        self.assertLessEqual(b["execution"]["scfCalls"], a["execution"]["scfCalls"])
        self.assertEqual(b["trajectory"][-1]["energy"], b["energy"])
        self.assertGreater(min(np.subtract([f["energy"] for f in b["trajectory"][:-1]], b["energy"])), -1e-6)

    def test_failed_optimization_falls_back_to_conventional_integrals(self):
        with mock.patch.object(fitted, "solve", side_effect=RuntimeError("test")) as failing:
            a, b = self.both(task="opt", basis="sto-3g")
        failing.assert_called_once()
        self.assertIn("integralFallback", b["execution"])
        self.assertEqual(len(a["trajectory"]), len(b["trajectory"]))
        self.assertAlmostEqual(a["energy"], b["energy"], places=9)

    def test_retry_never_splices_force_surfaces(self):
        real = fitted.solve
        calls = []
        def stop_at_second_geometry(*args, **kwargs):
            calls.append(True)
            if len(calls) == 2:
                raise RuntimeError("failed trial point")
            return real(*args, **kwargs)
        with mock.patch.object(fitted, "solve", side_effect=stop_at_second_geometry):
            a, b = self.both(task="opt", basis="sto-3g")
        self.assertEqual(b["electronicSettings"]["integrals"], "conventional")
        self.assertEqual(len(calls), 2)
        self.assertNotIn("fitted", b["execution"])
        self.assertEqual(a["execution"]["scfCalls"], b["execution"]["scfCalls"])
        self.assertAlmostEqual(a["energy"], b["energy"], places=9)

    def test_excited_states(self):
        a, b = self.both("pbe0", "tddft", roots=3)
        np.testing.assert_allclose([e["energyEV"] for e in b["excitations"]], [e["energyEV"] for e in a["excitations"]], atol=2e-3)

    def test_requests_outside_the_core_stay_conventional(self):
        for options in (dict(solvent="ddcosmo"), dict(x2c=True), dict(newton=True)):
            with self.subTest(options=options):
                a, b = self.both(basis="sto-3g", **options)
                self.assertEqual(b["electronicSettings"]["integrals"], "conventional")
                self.assertAlmostEqual(a["energy"], b["energy"], places=10)
        with self.assertRaises(ValueError):
            self.both(ri=True)

        a, b = self.both("uhf", atoms="H 0 0 0; H 0 0 .74", multiplicity=3)       # no beta electron
        self.assertEqual(b["electronicSettings"]["integrals"], "conventional")

if __name__ == "__main__":
    unittest.main()
