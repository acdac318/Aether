"""Conformer search must select the same labelled structures after pruning."""
import itertools
import math
from pathlib import Path
import runpy
import unittest
from unittest.mock import Mock, patch

import numpy as np

source = Path(__file__).resolve().parents[1] / "bridge/quantum_conformers.py"
qc = runpy.run_path(str(source))["proposals"].__globals__


def exhaustive(x, y, symmetries):
    best = math.inf
    for perm in symmetries:
        point = qc["align"](x, y[perm])
        value = float(np.linalg.norm(point-x)/math.sqrt(len(x)))
        if value < best:
            best, saved = value, point
    return best, saved


class ConformerPruning(unittest.TestCase):
    def test_nearest_and_duplicate_at_boundary(self):
        rng = np.random.default_rng(5317)
        for n, offset in ((5, 0.), (11, 25000.), (40, 0.)):
            x = rng.normal(size=(n, 3)) + offset
            perms = [rng.permutation(n) for _ in range(60)]
            y = x[np.argsort(perms[-2])] + rng.normal(0., .07, x.shape)
            target, point = exhaustive(x, y, perms)
            rms, selected = qc["closest"](x, y, perms)
            self.assertEqual(rms, target)
            np.testing.assert_array_equal(selected, point)
            self.assertTrue(qc["_duplicate"](x, y, perms, target))
            self.assertFalse(qc["_duplicate"](x, y, perms, np.nextafter(target, 0.)))

    def test_chirality_and_label_order(self):
        x = np.array([[0.,0,0], [1,0,0], [0,2,0], [0,0,3]])
        mirror = x * [-1., 1., 1.]
        perms = [np.array(p) for p in itertools.permutations(range(4))]
        self.assertFalse(qc["_duplicate"](x, mirror, perms, 1.e-6))
        with patch.dict(qc, align=Mock(wraps=qc["align"])):
            self.assertTrue(qc["_duplicate"](x, x, perms, 1.e-8))
            self.assertEqual(qc["align"].call_count, 1)
        # The selected isotope is a graph colour, even for equivalent hydrogens.
        _, _, perms, _ = qc["graph"](["N","H","H","H"], x,
                [[1,2],[1,3],[1,4]], [2], lambda: None)
        rows = list(perms)
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(p[1] == 1 for p in rows))

    def test_proposal_gradient_with_and_without_outer_restraints(self):
        # Check the forces on displaced structures with the original anchor
        # held fixed, as in a line search.
        for elements, sites, coords in (
            (["O","H","H"], [2], [[0,0,0],[.96,0,0],[-.31,.91,0]]),
            (["O","O","H","H"], [3], [[0,0,0],[1.47,0,0],[-.30,.9,0],[1.77,.85,.27]]),
        ):
            x = np.array(coords, float)
            check = lambda: None
            adj, rotors, perms, cov = qc["graph"](elements, x, None, sites, check)
            original = qc["minimize"]

            def audit(f, q, **kwargs):
                p = q + np.linspace(-.03, .02, len(q))
                grad = f(p)[1]
                h = 1.e-5
                numeric = [(f(p+h*u)[0]-f(p-h*u)[0])/(2*h) for u in np.eye(len(q))]
                np.testing.assert_allclose(grad, numeric, rtol=2.e-8, atol=3.e-9)
                return original(f, q, **kwargs)

            with patch.dict(qc, minimize=audit):
                qc["proposals"](elements, x, adj, rotors, cov, list(perms), dict(samples=1), check)

    def test_selection_matches_independent_full_rescan(self):
        # Torsion candidates with all atom labels fixed. The original acquisition
        # criterion rescans the full selected set at every stage.
        x = np.array([[0.,0,0],[1.47,0,0],[-.30,.9,0],[1.77,.85,.27]])
        elements = ["O","O","H","H"]
        check = lambda: None
        adj, rotors, perms, cov = qc["graph"](elements, x,
            [[1,2],[1,3],[2,4]], [3], check)
        perms = list(perms)
        job = dict(samples=6, refine=6, rmsdA=1.e-6, seed=137)
        original = qc["closest"]
        with patch.dict(qc, closest=Mock(wraps=original)):
            result, _ = qc["proposals"](elements,x,adj,rotors,cov,perms,job,check)
            n = len(result)
            self.assertGreaterEqual(n, 4)
            self.assertEqual(qc["closest"].call_count, n*(n-1)//2)
        pool = sorted(result, key=lambda p: p["score"])
        picked = [pool.pop(0)]
        while pool:
            def key(p):
                dist = min(exhaustive(p["x"], q["x"], perms)[0] for q in picked)
                return p["score"]-p["spread"]-.025*min(2., dist)
            picked.append(pool.pop(min(range(len(pool)), key=lambda i: key(pool[i]))))
        self.assertEqual(list(map(id, result)), list(map(id, picked)))


if __name__ == "__main__":
    unittest.main()
