"""Geometry-local curvature and SCF operators for doublet H-bonded dimers."""
import copy
import os
from pathlib import Path
import runpy
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib
import scipy

fixtures = runpy.run_path(str(Path(__file__).with_name("optimization_water_doublet_test.py")))
run = fixtures["run"]
operators = fixtures["jobs"]["_uhf_trial_operators"]
curvature = fixtures["jobs"]["_uhf_curvature"]


class OHBuffers(unittest.TestCase):
    def test_pair_permutations_and_limits(self):
        rng = np.random.default_rng(310)
        for n in (13, 24):
            # Do not rely on molecular symmetries to hide an indexing error.
            eri = rng.normal(size=(n,)*4)
            mol = SimpleNamespace(nao=n, max_memory=768)
            mf = SimpleNamespace(mol=mol, _eri=eri, make_rdm1=lambda: None,
                                 get_fock=lambda **_: fields,
                                 mo_occ=np.array([np.arange(n)<10,np.arange(n)<9]))
            fields = rng.normal(size=(2,n,n))
            blocks, fock = operators(mf, np.eye(n))
            i,j,coulomb,exchange = blocks
            np.testing.assert_array_equal(coulomb, eri[i[:,None],j[:,None],i,j])
            np.testing.assert_array_equal(exchange, eri[i[:,None],i,j[:,None],j]+eri[i[:,None],j,j[:,None],i])
            for _ in range(2):
                mf.mo_coeff = rng.normal(size=(2,n,n))
                expected, split = curvature(mf,np.eye(n))
                actual, pos = curvature(mf,np.eye(n),pairs=blocks,fock=fock)
                self.assertEqual(pos, split)
                np.testing.assert_array_equal(expected,actual)
                fields = fock = rng.normal(size=(2,n,n))
            for trial in (eri.T, eri.ravel(), eri.astype(np.float32), None):
                mf._eri = trial
                self.assertEqual(operators(mf,None),(None,None))
            mf._eri = eri
            mol.max_memory = 1
            self.assertEqual(operators(mf,None),(None,None))

    @unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "qualified UHF path")
    def test_restart_rebuilds_trial(self):
        q = fixtures["request"]()
        for atom,(x,y,z) in zip(q["atoms"],[(.02,.01,0.),(-.19,.92,.02),(2.76,.08,-.02),
                                           (1.80,.02,.04),(3.14,-.69,.6)]):
            atom.update(x=x,y=y,z=z)
        calls = []
        def collect(mf, core):
            result = operators(mf,core)
            self.assertIsNotNone(result[0])
            calls.append(mf.mol.atom_coords().copy())
            return result

        with lib.with_omp_threads(1), patch.dict(os.environ,**fixtures["env"],AETHER_UHF_ONE_BODY="auto"), \
                patch.dict(run.__globals__,_uhf_trial_operators=collect):
            with patch.dict(os.environ,AETHER_OH_TRIAL_BUFFERS="off"):
                ref = run(copy.deepcopy(q),verbose=0)
            self.assertFalse(calls)
            with patch.dict(os.environ,AETHER_OH_TRIAL_BUFFERS="auto"):
                out = run(copy.deepcopy(q),verbose=0)
        self.assertFalse(fixtures["validate"](q,out))
        ex = out["execution"]
        self.assertEqual(ex["internalUHF"]["restarts"],1)
        self.assertEqual(len(calls),ex["scfCalls"]+1)
        np.testing.assert_array_equal(calls[0],calls[1])
        for key in ("energy","trajectory","maxGradientHaBohr","spinSquare","frequencies",
                    "modes","massSeries","charges","spinPopulations","dipole"):
            self.assertEqual(ref[key],out[key],key)
        for key in ("optimization","internalUHF","uhfBranch","waterStationarity"):
            self.assertEqual(ref["execution"][key],ex[key],key)


if __name__ == "__main__":
    unittest.main()
