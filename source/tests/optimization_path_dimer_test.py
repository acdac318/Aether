"""RHF path SCF and flexible hydrogen-bond coordinates share the same force test."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy
from pyscf import lib

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"jobs.py"))


class FragmentPath(unittest.TestCase):
    def test_bound_after_mapping(self):
        # The Jacobian at the origin predicts a safe step, but the mapped
        # heavy atom actually moves beyond the radius on the first attempt.
        z = np.array([9., 1., 9., 1.])
        x0 = np.zeros(12)
        target = x0.copy()
        target[0] = .0029
        accepted = x0.copy()
        mapped = []
        evaluated = []
        def chart(q):
            y = q.copy()
            y[0] += 20.*q[0]**2
            mapped.append(y[0])
            j = np.eye(12)
            j[0,0] += 40.*q[0]
            return y, j

        def point(x):
            size = z*np.linalg.norm((x-accepted).reshape(-1,3),axis=1)
            self.assertLessEqual(size.max(), .5)
            evaluated.append(x[0])
            g = x-target
            return .5*(g@g), g

        def record(x):
            accepted[:] = x

        final = jobs["_relax_fragments"](chart, x0, point, record, 30, 1.e-7, core_charges=z)
        self.assertGreater(max(mapped)*z[0], .5)
        self.assertNotIn(max(mapped), evaluated)
        np.testing.assert_allclose(final, target, atol=1.e-7, rtol=0.)

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__) < "1.12.0", "needs BFGS hess_inv0")
    def test_hf_dimer_auto(self):
        q = dict(method="rhf", basis="sto-3g", task="opt", charge=0, multiplicity=1,
                 cores=1, memoryMB=768,
                 atoms=[dict(el="F",x=0.,y=0.,z=0.),dict(el="H",x=.94,y=.06,z=.02),
                        dict(el="F",x=2.73,y=.05,z=.1),dict(el="H",x=2.98,y=.08,z=1.01)],
                 pyscf=dict(aetherSCF="auto", maxCycle=100, optSteps=90,
                            convTol=1.e-11, optGradientTol=1.e-5))
        with patch.dict(os.environ, AETHER_PATH_METRIC="on", AETHER_PATH_DIMER="on",
                        AETHER_RHF_DIMER_OPT="auto"), lib.with_omp_threads(1):
            r = jobs["run"](q, verbose=0)
        self.assertTrue(r["optimizationConverged"] and r["converged"])
        self.assertLessEqual(r["maxGradientHaBohr"], q["pyscf"]["optGradientTol"])
        info = r["execution"]
        self.assertFalse(info["aether"]["trajectoryAlerts"])
        opt = info["optimization"]
        self.assertEqual((opt["metric"],opt["coordinates"]), ("dimer","flexible-dimer"))
        self.assertEqual(opt["accepted"]+opt["rejected"]+1, opt["evaluations"])
        self.assertEqual(opt["evaluations"], info["scfCalls"])
        pos = np.array([[[a[k] for k in "xyz"] for a in t["atoms"]] for t in r["trajectory"]])
        self.assertEqual(len(pos), opt["accepted"]+1)
        steps = np.linalg.norm(np.diff(pos, axis=0),axis=2)
        self.assertLessEqual(np.max(steps*[9.,1.,9.,1.])/lib.param.BOHR, .500001)


if __name__ == "__main__":
    unittest.main()
