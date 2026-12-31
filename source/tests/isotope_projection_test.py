"""Supplementary mass-set spectra against full PySCF normal modes."""
import copy
from itertools import product
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, __version__
from pyscf.hessian import thermo

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
trial = jobs["_isotope_spectra"]
points = "O 0 0 0; H .95 0 0; H -.24 .92 .05"
# Include nonphysical trial masses to cross the 32-row boundary.
weights = list(product((15.9949, 16.9991, 17.9992), (1.007825, 1.5, 2.014102, 3.016049),
                       (1.007825, 2.014102, 3.016049)))


@unittest.skipUnless(__version__=="2.15.1", "validated PySCF harmonic conventions")
class Projection(unittest.TestCase):
    def test_nonsymmetric_input_and_negative_mode(self):
        mol = gto.M(atom=points,basis="sto-3g",verbose=0)
        rng = np.random.default_rng(113)
        h = rng.standard_normal((3,3,3,3))
        x = trial(mol,h,weights)
        self.assertEqual(len(x),len(weights))
        for key in weights:
            ref = thermo.harmonic_analysis(mol,h,mass=np.array(key),imaginary_freq=False)
            np.testing.assert_allclose(x[key],ref["freq_wavenumber"],atol=1.e-8,rtol=0.)
            self.assertLess(min(x[key]),0.)

    def test_guarded_cases(self):
        mol = gto.M(atom=points,basis="sto-3g",verbose=0)
        line = gto.M(atom="O 0 0 0; H -1 0 0; H 1 0 0",basis="sto-3g",verbose=0)
        h = np.eye(9).reshape(3,3,3,3).transpose(0,2,1,3)
        self.assertFalse(trial(line,h,weights))
        self.assertFalse(trial(mol,h,weights[:31]))
        self.assertFalse(trial(mol,h*1e-9,weights))
        with patch.object(np.linalg,"svd",side_effect=np.linalg.LinAlgError):
            self.assertFalse(trial(mol,h,weights))
        with patch.object(np.linalg,"qr",side_effect=np.linalg.LinAlgError):
            self.assertFalse(trial(mol,h,weights))

    def test_independent_normal_modes_and_unchanged_scf(self):
        q = dict(task="optfreq",method="rhf",charge=0,multiplicity=1,basis="sto-3g",
                 atoms=[dict(el="O",x=0.,y=0.,z=0.),dict(el="H",x=.95,y=0.,z=0.),
                        dict(el="H",x=-.24,y=.92,z=.05)],cores=1,memoryMB=512,
                 pyscf=dict(masses=list(weights[0]),massSets=[list(x) for x in weights+weights],
                            convTol=1.e-11))
        def run(flag):
            with patch.dict(os.environ,AETHER_MASS_QR=flag),lib.with_omp_threads(1), \
                 patch.object(thermo,"harmonic_analysis",wraps=thermo.harmonic_analysis) as count:
                result = jobs["run"](copy.deepcopy(q),verbose=0)
                return result,count.call_count
        full,n = run("0")
        fast,m = run("1")
        self.assertEqual((n,m),(len(weights),1))
        for key in ("energy","atoms","frequencies","modes","trajectory","maxGradientHaBohr"):
            self.assertEqual(full[key],fast[key],key)
        self.assertEqual(full["execution"]["scfCalls"],fast["execution"]["scfCalls"])
        for x,y in zip(full["massSeries"]["variants"],fast["massSeries"]["variants"],strict=True):
            self.assertEqual(x["masses"],y["masses"])
            self.assertEqual(x["imaginaryCount"],y["imaginaryCount"])
            np.testing.assert_allclose(x["frequencies"],y["frequencies"],rtol=0.,atol=1e-8)
            self.assertAlmostEqual(x["deltaZpeCm"],y["deltaZpeCm"],delta=1e-8)


if __name__=="__main__":
    unittest.main()
