"""Internal-coordinate trial isolation and factorization reuse."""
import runpy
from pathlib import Path
import unittest
import numpy as np

opt = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/internal_opt.py"))


class ChartReuse(unittest.TestCase):
    def test_rejection_restarts_at_accepted_geometry(self):
        class Chart(opt['Internals']):
            def eval(self, x):
                evaluated.append(x.copy())
                return super().eval(x)

        evaluated, calls, accepted = [], [], []
        x = np.array([[0.,0.,0.], [1.5,0.,0.]])

        def radial(y):
            calls.append(y.copy())
            delta = y[1] - y[0]
            r = np.linalg.norm(delta)
            g = (100*(r-1.46)/r)*delta
            return 50*(r-1.46)**2, np.array([-g, g])

        z, e, g, trace, ok = opt["minimise"](
            "HH", x, radial, gmax=1.e-10, state={"ic": Chart("HH", x)},
            callback=lambda y, *_: accepted.append(y.copy()))
        self.assertTrue(ok)
        self.assertEqual(len(trace), len(accepted))
        self.assertGreaterEqual(len(calls)-len(trace), 2)
        self.assertLess(e, 1.e-22)
        self.assertLess(abs(g).max(), 1.e-10)
        for point in accepted:
            self.assertEqual(sum(np.array_equal(y, point) for y in evaluated), 1)

    def test_linear_rebuild(self):
        x = np.array([[-2.2,.21,0.], [0.,0.,0.], [2.2,.21,0.]])
        chart = opt["Internals"]("OCO", x)
        self.assertIn("a", [c[0] for c in chart.c])
        def bend(y):
            v = y[0] + y[2] - 2*y[1]
            return v@v/2, np.array([v,-2*v,v])
        state = {"ic": chart}
        z, e, g, trace, ok = opt["minimise"]("OCO", x, bend, state=state, trust=.15)
        self.assertEqual(sum(c[0] == "l" for c in chart.c), 2)
        self.assertTrue(ok)
        self.assertLess(abs(g).max(), 3.e-5)
        self.assertEqual(set(state), {"ic", "H"})

    def test_nonplanar_jacobian(self):
        x = np.array([[0.,0.,0.], [2.55,0.,0.], [-1.,1.8,.5], [-1.,-1.8,.23],
                      [3.55,1.8,.3], [3.55,-1.8,-.5]])
        chart = opt["Internals"]("CCHHHH", x)
        self.assertEqual({c[0] for c in chart.c}, set("rato"))
        _, jac = chart.eval(x)
        np.testing.assert_allclose(jac.reshape(len(jac),-1,3).sum(axis=1), 0, atol=2.e-15)
        for j, axis in enumerate(np.eye(x.size)):
            dx = axis.reshape(x.shape)*1.e-5
            finite = chart.diff(chart.eval(x+dx)[0],chart.eval(x-dx)[0])/2.e-5
            np.testing.assert_allclose(jac[:,j], finite, atol=1.e-8, rtol=1.e-8)


if __name__ == "__main__":
    unittest.main()
