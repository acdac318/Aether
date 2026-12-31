"""Signed CI overlap regression. No electronic-structure solves required."""
from pathlib import Path
import runpy
import unittest

import numpy as np

api = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"state_average.py"))


def previous_kernel(left, right, d):
    return np.array([[np.sum(a * (d @ b @ d.T)) for b in right] for a in left])


class Products(np.ndarray):
    calls = 0

    def __matmul__(self, other):
        Products.calls += 1
        return super().__matmul__(other)


def inputs(roots, size):
    rng = np.random.default_rng(323+size)
    raw = rng.normal(size=(size, size, roots))
    paired = raw + raw.transpose(1, 0, 2)
    orthogonal = np.linalg.qr(paired.reshape(size*size, roots))[0]
    left = orthogonal.T.copy().reshape(roots, size, size)
    right = left[::-1].copy()
    right[::2] *= -1.
    rot = np.linalg.qr(rng.normal(size=(size, size)))[0]
    d = .9*np.eye(size)+.05*rot
    for array in (left, right, d):
        array.setflags(write=False)
    return left, right, d


class StateTransport(unittest.TestCase):
    def test_same_signed_sums_and_linear_number_of_products(self):
        for roots, size in ((2, 2), (4, 6), (8, 20)):
            with self.subTest(roots=roots, size=size):
                left, right, d = inputs(roots, size)
                counted = d.view(Products)
                Products.calls = 0
                previous_kernel(left, right, counted)
                self.assertEqual(Products.calls, 2*roots**2)
                Products.calls = 0
                api["_ci_overlaps"](left, right, counted)
                self.assertEqual(Products.calls, 2*roots)
                ref = previous_kernel(left, right, d)
                actual = api["_ci_overlaps"](left, right, d)
                self.assertEqual(actual.shape, ref.shape)
                self.assertEqual(actual.tobytes(), ref.tobytes())
                self.assertLess(actual[-1, 0], 0.)
                self.assertGreater(actual[-2, 1], 0.)

    def test_singular_noncontiguous_and_unequal_root_counts(self):
        left, right, d = inputs(4, 6)
        d = d.T.copy()
        d[-1] = 0.
        args = left[:2], right[::-1], d.T
        actual = api["_ci_overlaps"](*args)
        self.assertEqual(actual.shape, (2, 4))
        self.assertEqual(actual.tobytes(), previous_kernel(*args).tobytes())


if __name__ == "__main__":
    unittest.main()
