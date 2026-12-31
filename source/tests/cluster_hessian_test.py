"""Distinct-centre HF Hessians and first-order Fock matrices before CPHF."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf
from pyscf.hessian import thermo

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge/jobs.py"))
env = dict(AETHER_HESSIAN_SUM_RULE="on", AETHER_PAIR_HESSIAN="on", AETHER_PAIR_PACK="on",
           AETHER_CLUSTER_HESSIAN="on", AETHER_H1_SUM_RULE="on")


@unittest.skipUnless(sys.platform == "win32" and __version__ == "2.15.1", "qualified integral driver")
class ClusterHessian(unittest.TestCase):
    def test_all_centres(self):
        # Include an atom order where the recovered block is in the middle.
        cases = [("H .94 .06 .02;F 0 0 0;F 2.73 .05 .1;H 3.2 -.74 -.09",0),
                 ("O .01 .02 .03;H .96 .04 .01;O 2.81 .14 -.06;H 3.11 .75 .66;H 3.19 .45 -.8",1)]
        for atom,spin in cases:
            with self.subTest(spin=spin), lib.with_omp_threads(1), patch.dict(os.environ,env):
                m = gto.M(atom=atom,spin=spin,basis="6-31g",verbose=0,max_memory=768)
                f = (scf.UHF if spin else scf.RHF)(m)
                f.chkfile = None
                f.max_cycle = 120
                f.kernel()
                self.assertTrue(f.converged)
                h = f.Hessian()
                original = type(h).make_h1
                ref = f.Hessian().kernel()
                expected = h.make_h1(f.mo_coeff,f.mo_occ)
                seen = []

                def capture(self, coeff, occ, chkfile, atmlst, verbose):
                    result = original(self,coeff,occ,chkfile,atmlst,verbose)
                    seen.append((list(atmlst),result))
                    return result

                with patch.object(type(h),"make_h1",capture):
                    response = jobs["_vacuum_hessian"](h)
                self.assertEqual(len(seen),1)
                self.assertEqual(seen[0][0],[a for a in range(m.natm) if a != (0 if spin else 1)])
                np.testing.assert_allclose(seen[0][1],expected,atol=5.e-11,rtol=0)
                np.testing.assert_allclose(response,ref,atol=5.e-11,rtol=0)
                self.assertNotIn("make_h1",vars(h))
                self.assertNotIn("partial_hess_elec",vars(h))
                if not spin:
                    with patch.dict(os.environ,AETHER_PAIR_PACK="off",AETHER_H1_SUM_RULE="off"):
                        raw = jobs["_vacuum_hessian"](h)
                    np.testing.assert_allclose(raw,response,atol=5.e-11,rtol=0)
                    for masses in ([1.,19.,19.,1.],[2.,19.,19.,2.]):
                        def modes(H):
                            return thermo.harmonic_analysis(m,H,imaginary_freq=False,
                                                            mass=np.array(masses))["freq_wavenumber"]
                        np.testing.assert_allclose(modes(raw),modes(response),atol=1.e-7,rtol=0)

    def test_guards_and_cleanup(self):
        with lib.with_omp_threads(1), patch.dict(os.environ,env):
            m = gto.M(atom="O 0 0 0;C 0 0 1.24;H .91 .01 1.79;H -.90 .03 1.78",
                      basis="6-31g",verbose=0,max_memory=768)
            f = scf.RHF(m)
            f.chkfile = None
            f.kernel()
            self.assertTrue(f.converged)
            h = f.Hessian()
            args = (h,f.mo_energy,f.mo_coeff,f.mo_occ)
            with patch.dict(os.environ,AETHER_CLUSTER_HESSIAN="off"):
                self.assertIsNone(jobs["_pair_partial_hessian"](*args))
            with patch.object(h,"max_memory",.01):
                self.assertIsNone(jobs["_pair_partial_hessian"](*args))
            with patch.object(type(h),"make_h1",side_effect=ArithmeticError("test")):
                with self.assertRaisesRegex(ArithmeticError,"test"):
                    jobs["_vacuum_hessian"](h)
            self.assertNotIn("make_h1",vars(h))
            self.assertNotIn("partial_hess_elec",vars(h))


if __name__ == "__main__":
    unittest.main()
