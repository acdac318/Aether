"""Independent oscillator projections, residuals, parity and small-gap guards."""
import json
import runpy
import unittest
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

root = Path(__file__).resolve().parents[1]
solver = runpy.run_path(str(root/'bridge/instanton.py'))


def setup(shift=-.08, reverse=False, a=.42, barrier=.36, k=12., mass=12.):
    j = json.loads((root/'examples/instanton-splitting.json').read_bytes())
    j['spectralCheck'] = True
    t, y = j['coordinates']
    t.update(startA=-a, endA=a, barrierEV=barrier)
    y.update(massU=mass, shiftsA={'transfer': shift}, forceEVPerA2=k)
    if reverse:
        j['coordinates'].reverse()
    return solver['inputs'](j)[1]


def dense(s, masses, nx, ny):
    """Different construction via momentum and position matrices in the full space."""
    h = solver['HBAR']
    m, M = (masses[idx]*solver['U'] for idx in (s.t[0], s.m[0]))
    B, k, b, a = s.barrier[0], s.force[0], s.shifts[0, 0], abs(s.scale[0])

    def oscillator(n, mass, frequency):
        ladder = np.diag(np.sqrt(np.arange(1, n+4)), 1)
        q = np.sqrt(h/(2*mass*frequency))*(ladder+ladder.T)
        p = 1j*np.sqrt(h*mass*frequency/2)*(ladder.T-ladder)
        return q, (p@p).real/(2*mass)

    x, tx = oscillator(nx, m, np.sqrt(2*B/(m*a*a)))
    y, ty = oscillator(ny, M, np.sqrt(k/M))
    f = np.eye(nx+4)-x@x/(a*a)
    hx = tx+(B+.5*k*b*b)*(f@f)
    hy = ty+.5*k*(y@y)
    return (np.kron(hx[:nx,:nx], np.eye(ny)) + np.kron(np.eye(nx), hy[:ny,:ny])
            - k*b*np.kron(f[:nx,:nx], y[:ny,:ny]))


class Parity(unittest.TestCase):
    def test_hamiltonian_and_quotient(self):
        rng = np.random.default_rng(219)
        for s in (setup(), setup(.12, True, -.37), setup(0.), setup(0., k=.03, mass=50.)):
            for masses in (s.mass, np.where(s.deuterate, solver['DEUTERIUM'], s.mass)):
                terms = solver['_doublet_terms'](s, masses, 80, 20)
                for nx, ny in ((12, 5), (20, 7)):
                    H = dense(s, masses, nx, ny)
                    for parity in (0, 1):
                        idx = (np.arange(parity, nx, 2)[:,None]*ny + np.arange(ny)).ravel()
                        block = H[np.ix_(idx, idx)]
                        ab = solver['_doublet_band'](terms, nx, ny, parity)
                        projected = sum(np.diag(row[:len(idx)-i], -i) for i, row in enumerate(ab))
                        projected += np.tril(projected, -1).T
                        np.testing.assert_allclose(projected, block, rtol=2e-14, atol=1e-14)
                        state = rng.normal(size=nx*ny//2)
                        energy = solver['_doublet_energy'](terms, parity, state.reshape(-1, ny))
                        self.assertAlmostEqual(energy, (state@block@state)/(state@state), places=12)
                        ref = eigh(block, eigvals_only=True, subset_by_index=(0, 1))
                        val, err = solver['_doublet_roots'](terms, nx, ny, parity)
                        np.testing.assert_allclose(val, ref, rtol=0., atol=5e-13)
                        self.assertLess(err, 1e-12)

    def test_soft_spectator_blocks_doublet(self):
        s = setup(0., a=.22, barrier=.09, k=.1, mass=40.)
        r = solver['spectral_doublet'](s, s.mass, np.inf)
        self.assertFalse(r['converged'])
        self.assertIsNone(r['splittingEV'])
        last = r['refinements'][-1]
        self.assertLess(last['nextEV'], last['oddEV'])
        self.assertAlmostEqual(last['nextEV']-last['evenEV'],
                               solver['HBAR']*np.sqrt(.1/(40.*solver['U'])), places=14)

    def test_reflection_and_coordinate_order(self):
        a, b = setup(), setup(.08, True, -.42)
        for mass in (1.007825, 2.014102):
            r, t = [solver['spectral_doublet'](s, np.where(s.deuterate, mass, s.mass), np.inf)
                    for s in (a, b)]
            self.assertTrue(r['converged'] and t['converged'])
            self.assertAlmostEqual(r['splittingEV'], t['splittingEV'], places=13)
            self.assertEqual([row['basis'] for row in r['refinements']],
                             [[32,8], [48,12], [64,16], [80,20]])

    def test_deep_and_deadline(self):
        s = setup(.05, a=.71, barrier=.72, k=8, mass=16)
        d = np.where(s.deuterate, solver['DEUTERIUM'], s.mass)
        r = solver['spectral_doublet'](s, d, np.inf)
        self.assertFalse(r['converged'])
        self.assertIsNone(r['splittingEV'])
        with self.assertRaisesRegex(ValueError, 'deadline'):
            solver['spectral_doublet'](s, s.mass, 0.)


if __name__ == '__main__':
    unittest.main()
