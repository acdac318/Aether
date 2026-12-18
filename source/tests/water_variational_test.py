"""Independent quadratic-form test of water KE and hydrogen exchange symmetry."""
from pathlib import Path
import runpy
import unittest

import numpy as np

solver = runpy.run_path(str(Path(__file__).resolve().parents[1]/'tools/water_variational.py'))


class Water(unittest.TestCase):
    def test_exchange(self):
        points = solver['grid']['points']()
        self.assertEqual(points.shape, (184, 3))
        features = solver['features']
        np.testing.assert_array_equal(features(points, 8), features(points[:, [1, 0, 2]], 8))
        self.assertEqual(np.linalg.matrix_rank(features(points[:-24], 8)), 95)

    def test_kinetic_form(self):
        # Compare <u|T|u> against the gradients of the untransformed wavefunction
        # in the original mass metric. Trial packet has all mixed gradients.
        unit = solver['MASS']
        for iso, mass in [('H', 1.00782503), ('D', 2.01410178)]:
            h, a, b, t, shape = solver['hamiltonian'](
                lambda a,b,t: np.zeros(np.broadcast(a,b,t).shape),
                iso, 34, 41, (.6, 1.5, 46., 162.))
            x,y,z = np.broadcast_arrays((a-1.8)/.095, (b-2.0)/.112, (t-1.75)/.123)
            q = np.array([x,y,z]).reshape(3,-1)
            f = np.array([[1.,-.22,.16],[-.22,1.1,.32],[.16,.32,1.12]]) @ q
            u = np.exp(-.5*np.sum(f*q, axis=0)).reshape(shape)
            ga,gb,gt = -f.reshape((3,)+shape) / np.array([.095,.112,.123])[:,None,None,None]
            ga,gb,gt = ga-1/a, gb-1/b, gt-.5/np.tan(t)
            inv = 1/(unit*15.99491462)
            mu = inv+1/(unit*mass)
            metric = .5*mu*(ga**2+gb**2+gt**2*(a**-2+b**-2))
            metric += inv*(np.cos(t)*(ga*gb-gt**2/(a*b))-np.sin(t)*(ga/b+gb/a)*gt)
            u /= np.linalg.norm(u)
            expect = np.sum(metric*u**2)
            calc = (h@u.ravel()).reshape(shape)
            self.assertAlmostEqual(np.sum(u*calc), expect, delta=1.e-10)
            swap = u.swapaxes(0,1).ravel()
            np.testing.assert_allclose(h@swap,calc.swapaxes(0,1).ravel(),atol=1.e-13,rtol=0)
            self.assertAlmostEqual(swap@calc.ravel(), u.ravel()@(h@swap), delta=1.e-13)


if __name__ == '__main__':
    unittest.main()
