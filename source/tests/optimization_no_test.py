"""NO 2Π: recover the unseeded UHF minimum while preserving explicit state choices."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
check = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


def job(r, rotated=False, **opts):
    axis = np.array([.36,.48,.80]) if rotated else np.array([0.,0.,1.])
    atoms = [dict(el=el,x=float(x),y=float(y),z=float(z)) for el,(x,y,z) in zip("NO",[axis*0,r*axis])]
    return dict(method="uhf", task="opt", basis="6-31g", atoms=atoms,
                multiplicity=2, charge=0, cores=1, memoryMB=768,
                pyscf=dict(convTol=1.e-11, optGradientTol=1.e-5, maxCycle=100,
                           optSteps=40, **opts))


@unittest.skipUnless(pyscf.__version__ == "2.15.1","verified optimizer version")
class NitricOxide(unittest.TestCase):
    def test_displaced_and_rotated(self):
        energies = []
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_UHF_OPT="auto",
                                                AETHER_OPT_METRIC="auto"):
            for q in [job(1.36),job(1.26,True),job(1.17)]:
                r = jobs["run"](q,verbose=0)
                self.assertFalse(check(q,r))
                a = r["execution"]
                record = a["noPiBranch"]
                self.assertEqual(record["checked"],a["optimization"]["evaluations"])
                self.assertEqual(record["checked"],a["internalUHF"]["checked"])
                self.assertGreaterEqual(a["internalUHF"]["minCurvature"],-1.e-5)
                self.assertEqual(record["piElectrons"],[3,2])
                self.assertAlmostEqual(record["spinExcess"],r["spinSquare"]-.75)
                self.assertGreater(record["spinExcess"],.1)
                self.assertLessEqual(r["maxGradientHaBohr"],1.e-5)
                energies.append(r["energy"])
        self.assertLess(max(energies)-min(energies),2.e-10)

    def test_explicit_guess_preserved(self):
        with lib.with_omp_threads(1):
            r = jobs["run"](job(1.14,guess="minao"),verbose=0)
        self.assertNotIn("noPiBranch",r["execution"])

    def test_seed_and_wrong_pi_space(self):
        with lib.with_omp_threads(1):
            m = gto.M(atom="O 0 0 1.26; N 0 0 0",basis="6-31g",spin=1,verbose=0)
            mf = scf.UHF(m)
            dm = jobs["_no_minao"](mf,None)
            np.testing.assert_allclose(np.einsum("sij,ji->s",dm,mf.get_ovlp()),m.nelec,
                                       rtol=0,atol=1.e-12)
            mf.chkfile = None
            mf.conv_tol = 1.e-11
            mf.kernel(dm0=dm)
            self.assertTrue(mf.converged)
            jobs["_check_no_pi"](mf,{})
            # Swap an occupied core sigma with a virtual pi orbital.
            loc = m.ao_loc_nr()
            xy = [j for i in range(m.nbas) if m.bas_angular(i)==1
                  for j in (loc[i],loc[i]+1)]
            c = mf.mo_coeff[0]
            virtual = np.flatnonzero(mf.mo_occ[0]==0)
            v = virtual[np.linalg.norm(c[xy][:,virtual],axis=0).argmax()]
            c[:,[0,v]] = c[:,[v,0]]
            with self.assertRaisesRegex(ValueError,"pi branch"):
                jobs["_check_no_pi"](mf,{})


if __name__=="__main__":
    unittest.main()
