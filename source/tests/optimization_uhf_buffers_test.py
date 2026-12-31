"""A UHF trial may reuse operators, never the previous trial's density."""
from collections import Counter
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib

base = runpy.run_path(str(Path(__file__).with_name("optimization_radical_modes_test.py")))
jobs = base["jobs"]


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1",
                     "Small UHF geometry buffers")
class TrialMatrices(unittest.TestCase):
    def test_rejected_step_and_full_endpoint(self):
        q = base["sample"]("C")
        q["atoms"] = [dict(el=e, x=x, y=y, z=z) for e, x, y, z in
                      [("H", -.9, -.11, .03), ("H", .69, .96, -.19), ("C", .01, .012, -.02)]]
        q["pyscf"].update(masses=[1.007825032, 1.007825032, 0.],
                           massSets=[[2.014101778, 2.014101778, 0.], [2.014101778, 1.007825032, 0.]])
        original = gto.Mole.intor
        calls = {}
        captured = []
        lookup = jobs["_uhf_one_body"]

        def probe(mf):
            val = lookup(mf)
            if val[0] is not None:
                captured.append(mf)
            return val

        def count(m, key, *a, **kw):
            calls[flag][key] += 1
            return original(m, key, *a, **kw)

        results = []
        for flag in ("off", "auto"):
            calls[flag] = Counter()
            with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_UHF_ONE_BODY=flag,
                    AETHER_UHF_OPT="auto", AETHER_INTERNAL_OPT="auto", AETHER_UHF_HYDRIDE="auto",
                    AETHER_OPT_SPECTRUM="auto", AETHER_SMALL_IP="auto", AETHER_OPT_METRIC="auto"), \
                    patch.dict(jobs["run"].__globals__, _uhf_one_body=probe), \
                    patch.object(gto.Mole, "intor", count):
                results.append(jobs["run"](q, verbose=0))
            if flag == "off":
                self.assertFalse(captured)
        old, new = results
        for field in ("trajectory", "energy", "maxGradientHaBohr", "spinSquare",
                      "charges", "dipole", "spinPopulations", "frequencies", "modes", "massSeries"):
            self.assertEqual(old[field], new[field], field)
        ex = new["execution"]
        self.assertEqual(ex["optimization"], old["execution"]["optimization"])
        self.assertGreater(ex["optimization"]["rejected"], 0)
        self.assertTrue(ex["uhfBranch"]["spectrumStationary"])
        self.assertGreater(ex["hydrideStationarity"]["endpointChecks"], 0)
        for prefix in ("int1e_ovlp", "int1e_kin", "int2e_ip1_sph"):
            def total(flag):
                return sum(n for k, n in calls[flag].items() if k.startswith(prefix))
            self.assertLess(total("auto"), total("off"), prefix)
        mf = captured[-1]
        h, s = lookup(mf)
        np.testing.assert_array_equal(h, mf.get_hcore())
        np.testing.assert_array_equal(s, mf.get_ovlp())
        with patch.object(mf, "get_ovlp", return_value=s):
            self.assertEqual(lookup(mf), (None, None))
        for a in (mf.mol._env, mf.mol._bas, mf.mol._atm):
            saved = a.flat[-1]
            a.flat[-1] += 1
            try:
                self.assertEqual(lookup(mf), (None, None))
            finally:
                a.flat[-1] = saved
        mf.mol.set_geom_(mf.mol.atom_coords() + .01, unit="Bohr", inplace=True)
        self.assertEqual(lookup(mf), (None, None))


if __name__ == "__main__":
    unittest.main()
