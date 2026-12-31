"""Numerical and dispatch checks for unpolarized LDA/VWN without Aether DLLs."""
import importlib.util
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
from pyscf.dft import libxc

SOURCE = Path(__file__).resolve().parents[1] / 'bridge' / 'desktop_native.py'
spec = importlib.util.spec_from_file_location('desktop_native', SOURCE)
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)


class PortableVWN(unittest.TestCase):
    def setUp(self):
        for guard in (patch.dict(os.environ, {'AETHER_RUST': '1'}),
                      patch.object(native, 'kernel_library', return_value=None)):
            guard.start()
            self.addCleanup(guard.stop)
        self.kernel = self.bind()
        self.assertIsNotNone(self.kernel)
        self.assertEqual(self.kernel.backend, 'numpy')

    @staticmethod
    def bind():
        return native.vwn_functions(libxc.eval_xc, (None, '1'))

    def check_libxc(self, rho):
        original = rho.copy()
        ex, vx = libxc.eval_xc('lda,vwn', original, spin=0, deriv=1)[:2]
        e, v = self.kernel(rho)
        np.testing.assert_array_equal(rho, original)
        for actual, expected in ((e, ex), (v, vx[0])):
            self.assertEqual(actual.dtype, np.float64)
            self.assertEqual(actual.shape, rho.shape)
            np.testing.assert_allclose(actual, expected, rtol=6e-15, atol=3e-16,
                                       equal_nan=False)

    def test_cutoffs_and_roundoff(self):
        # Include the LibXC-dependent boundary and points outside the tie window.
        edges = [cut + np.spacing(cut)*np.arange(-64, 65) for cut in (1e-15, 2e-15)]
        self.check_libxc(np.r_[-1e-16, 0., edges[0], edges[1], 1e6])

    def test_random_densities_and_short_final_block(self):
        rho = 10.**np.random.default_rng(6524).uniform(-18., 6., 16384+19)
        rho[16383:16386] = [2e-15, 1e-15, 2e-15]
        rho.setflags(write=False)
        self.check_libxc(rho)

    def test_dense_vacuum_then_edge(self):
        # Exercise both fast branches before a mixed tail needs scratch.
        n = 16384
        rho = np.r_[np.geomspace(3e-15, 1e5, n),
                    np.linspace(-1e-17, np.nextafter(1e-15, 0.), n),
                    2e-15, np.nextafter(2e-15, 1.), 1e-15]
        rho.setflags(write=False)
        self.check_libxc(rho)
        for bad in (np.nan, -np.inf, np.inf):
            x = np.zeros(n)
            x[-1] = bad
            self.assertIsNone(self.kernel(x))

    def test_bulk_and_mixed_tiles_share_no_state(self):
        n = 16384
        dense = np.geomspace(1e-12, 1e3, 2*n+23)
        dense.setflags(write=False)
        e, v = self.kernel(dense)
        self.check_libxc(dense)
        mixed = dense.copy()
        mixed[n:2*n] = 0.
        mixed[-3:] = [1e-15, 2e-15, 0.]
        self.check_libxc(mixed)
        for a, b in zip((e, v), self.kernel(dense)):
            np.testing.assert_array_equal(a, b)
        for bad in (np.nan, -np.inf, np.inf, 1e7):
            mixed[-1] = bad
            self.assertIsNone(self.kernel(mixed))

    def test_windows_fp64_newton_and_vacuum(self):
        from decimal import Decimal, localcontext
        with patch.object(native, 'target', return_value='x86_64-pc-windows-msvc'):
            self.kernel = self.bind()
        original = native._vwn_numpy
        roots = []

        def capture(r, energy, root, scratch_rows=None):
            roots.append(root.copy())
            original(r, energy, root, scratch_rows)

        bulk = np.geomspace(2.01e-15, 1e6, 16384)
        mixed = np.r_[bulk, bulk, 1e-15, -1., 0., 2e-15, np.nextafter(2e-15, 0.)]
        mixed[16384] = 0.
        mixed.setflags(write=False)
        with patch.object(native, '_vwn_numpy', capture), np.errstate(all='raise'):
            self.check_libxc(mixed)
        # Identical densities inside pure and mixed blocks take the same path.
        np.testing.assert_array_equal(roots[0][1:], roots[1][1:])
        with localcontext() as ctx:
            ctx.prec = 60
            for val, got in zip(np.maximum(mixed, 1e-15)[::127], np.concatenate(roots)[::127]):
                n = Decimal.from_float(float(val))
                exact = float(n ** (Decimal(1)/3))
                self.assertLessEqual(abs(got - exact), np.spacing(exact))

    def test_scratch_reused_after_mixed_and_dense_tiles(self):
        n = 16384
        rho = np.geomspace(1e-11, 1e2, 2*n+11)
        rho[::2*n] = 0.
        rho.setflags(write=False)
        with patch.object(np, 'empty', wraps=np.empty) as allocate:
            e, v = self.kernel(rho)
        # Output arrays use empty_like. Include the short mixed tail and
        # require no extra full row for locating points near the cutoff.
        full = [int(np.prod(c.args[0])) for c in allocate.call_args_list
                if c.args and np.prod(c.args[0]) >= n]
        self.assertLessEqual(sum(full), 4*n)
        for expected, got in zip(self.kernel(rho.copy()), (e, v)):
            np.testing.assert_array_equal(expected, got)
        self.check_libxc(rho)

    def test_numpy_platform_dispatch(self):
        rho = np.geomspace(1e-11, 1e5, 129)
        for target, refined in [('x86_64-pc-windows-msvc', True),
                                ('x86_64-unknown-linux-gnu', False)]:
            with patch.object(native, 'target', return_value=target):
                evaluate = self.bind()
            with patch.object(np, 'log2', wraps=np.log2) as logarithm:
                self.assertIsNotNone(evaluate(rho))
                self.assertEqual(logarithm.called, refined)

    def test_energy_derivative(self):
        # v = d[rho * epsilon(rho)]/d rho, away from either density cutoff.
        rho = np.geomspace(1e-10, 2e4, 37)
        h = rho*1e-3

        def energy(r):
            return r*self.kernel(r)[0]

        centered = (8*(energy(rho+h)-energy(rho-h))
                    - (energy(rho+2*h)-energy(rho-2*h)))/(12*h)
        np.testing.assert_allclose(self.kernel(rho)[1], centered, rtol=1e-10, atol=0.)

    def test_unsupported_arrays_leave_work_to_libxc(self):
        misaligned = np.ndarray((2,), dtype=np.float64, buffer=bytearray(17), offset=1)
        invalid_tail = np.ones(16385)
        invalid_tail[-1] = np.nan
        for rho in (np.empty(0), np.ones((2, 7)), np.ones(3, dtype=np.float32),
                    np.ones(4)[::2], misaligned, invalid_tail, np.array([-np.inf]),
                    np.array([np.inf]), np.array([np.nextafter(1e6, np.inf)])):
            with self.subTest(shape=rho.shape, dtype=rho.dtype):
                self.assertIsNone(self.kernel(rho))

    def test_custom_functional_before_and_after_binding(self):
        with patch.object(libxc, '_CUSTOM_FUNC_R', {'lda,vwn': object()}, create=True):
            self.assertIsNone(self.bind())
            self.assertIsNone(self.kernel(np.ones(8)))
        with patch.object(libxc, 'parse_xc', return_value=((0., 0., 0.), ((1, 1.),))):
            self.assertIsNone(self.bind())
        self.assertIsNone(native.vwn_functions(lambda *args: None, (None, '1')))
        with patch.dict(os.environ, {'AETHER_RUST': 'off'}):
            self.assertIsNone(self.bind())

    def test_rejects_incorrect_potential_during_binding(self):
        compute = native._vwn_numpy

        def wrong_derivative(r, e, v, scratch_rows=None):
            compute(r, e, v, scratch_rows)
            v += 1e-9

        with patch.object(native, '_vwn_numpy', wrong_derivative):
            self.assertIsNone(self.bind())


if __name__ == '__main__':
    unittest.main()
