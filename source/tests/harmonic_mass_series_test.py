"""One BO Hessian, independent rotational projection for each mass set."""
import copy
import math
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, scf, lib
from pyscf.data import nist

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))
api = runpy.run_path(str(root/"bridge/study_api.py"))
h, d = 1.007825, 2.014102
water = dict(kind="pyscf",task="optfreq",charge=0,multiplicity=1,basis="sto-3g",method="rhf",
    memoryMB=1024,cores=1,atoms=[dict(el="O",x=0,y=0,z=0),dict(el="H",x=.93,y=.07,z=0),
    dict(el="H",x=-.24,y=.94,z=.02)],pyscf=dict(convTol=1.e-11,optGradientTol=3e-6,
        masses=[0,h,h],massSets=[[0,h,d],[0,d,d],[0,h,h],[0,d,d],[0,0,0]]))


def projected(mol, hessian, masses):
    # Remove rigid motions by SVD independently of PySCF harmonic_analysis.
    m = np.array(masses)
    x = mol.atom_coords()
    x -= np.average(x,weights=m,axis=0)
    rotations = np.cross(np.eye(3)[None,:,:],x[:,None,:]).transpose(0,2,1).reshape(-1,3)
    mass = np.repeat(m**.5,3)
    rigid = np.column_stack((np.tile(np.eye(3),(len(m),1)),rotations))*mass[:,None]
    u,s,_ = np.linalg.svd(rigid,full_matrices=True)
    q = u[:,s.size:]/mass[:,None]
    k = hessian.transpose(0,2,1,3).reshape(mass.size,mass.size)
    w = np.linalg.eigvalsh(q.T@((k+k.T)*.5)@q)
    return np.sign(w)*np.sqrt(abs(w)*nist.HARTREE2J/nist.ATOMIC_MASS)/(2*np.pi*nist.BOHR_SI*nist.LIGHT_SPEED_SI*100)


class MassSeries(unittest.TestCase):
    def test_fresh_reference_and_unique_work(self):
        with lib.with_omp_threads(1),patch.dict(jobs["run"].__globals__,
                _vacuum_hessian=unittest.mock.Mock(wraps=jobs["_vacuum_hessian"])) as patched:
            result=jobs["run"](water,verbose=0)
            self.assertEqual(patched["_vacuum_hessian"].call_count,1)
            self.assertLessEqual(result["maxGradientHaBohr"],3e-6)
            series=result["massSeries"]
            self.assertEqual(series["uniqueSpectra"],4)
            rows=series["variants"]
            self.assertEqual(rows[1],rows[3])
            self.assertEqual(rows[2]["deltaZpeCm"],0.)
            self.assertLess(rows[1]["deltaZpeCm"],0.)
            self.assertEqual(rows[4]["masses"],series["naturalMasses"])
            self.assertEqual(checks["rejection"](water,result),"")
            self.assertEqual(api["extract"](result)["massSet2.deltaZpeCm"],rows[1]["deltaZpeCm"])
            mol=gto.M(atom=[(a["el"],[a[c] for c in "xyz"]) for a in result["atoms"]],
                      basis="sto-3g",verbose=0)
            cold=scf.RHF(mol)
            cold.chkfile=None
            cold.conv_tol=1e-12
            cold.conv_tol_grad=1e-9
            cold.kernel()
            self.assertTrue(cold.converged)
            self.assertLess(abs(cold.e_tot-result["energy"]),1e-9)
            full=cold.Hessian().kernel()
            for row in [result]+rows:
                np.testing.assert_allclose(row["frequencies"],projected(mol,full,row["masses"]),
                                           rtol=0,atol=.001)
            for key,x in (("deltaZpeCm",1.),("imaginaryCount",-1),("masses",[0,h,h]),("frequencies",[1.])):
                bad=copy.deepcopy(result)
                bad["massSeries"]["variants"][0][key]=x
                self.assertTrue(checks["rejection"](water,bad))
            result["maxGradientHaBohr"]=4e-6
            self.assertTrue(checks["rejection"](water,result))

    def test_unoptimized_and_unstable(self):
        q=copy.deepcopy(water)
        q["task"]="freq"
        del q["pyscf"]["optGradientTol"]
        with lib.with_omp_threads(1):
            result=jobs["run"](q,verbose=0)
        rows=result["massSeries"]["variants"]
        self.assertTrue(all(row["deltaZpeCm"] is None for row in rows))
        self.assertEqual(checks["rejection"](q,result),"")
        rows[0]["frequencies"][0]=-2.
        rows[0]["imaginaryCount"]=1
        self.assertIn("imaginary-mode-review",checks["observe"](q,result))
        rows[0]["deltaZpeCm"]=1.
        self.assertTrue(checks["rejection"](q,result))

    def test_preflight(self):
        for value in ([[]],[[True,d,h]],[[float("nan"),h,h]],[[0,h,351]],[[0,h,d]]*257,None,{}):
            with self.assertRaises(ValueError):
                checks["preflight"](dict(water,pyscf=dict(massSets=value)))
        for tol in (4e-5,0,math.inf,True):
            with self.assertRaises(ValueError):
                checks["preflight"](dict(water,pyscf=dict(optGradientTol=tol)))
        with self.assertRaises(ValueError):
            checks["preflight"](dict(water,task="sp",pyscf=dict(massSets=[[0,h,h]])))


if __name__=="__main__":
    unittest.main()
