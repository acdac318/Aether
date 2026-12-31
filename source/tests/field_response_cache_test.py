"""Verify exact reuse of field-independent RHF data, including direct SCF."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull
import numpy as np
from pyscf import lib
from pyscf.scf import hf

lib.num_threads(1)
run=runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"response.py"))["run"]
water=[dict(el=el,x=0.,y=y,z=z) for el,y,z in
       (("O",0.,0.),("H",.75695,.58588),("H",-.75695,.58588))]


class FieldResponseCacheTest(unittest.TestCase):
    def test_raman_displacements_and_fields(self):
        source=hf.SCF.kernel
        geometries=[]
        arrays=[]
        def capture(mf,*a,**kw):
            e=source(mf,*a,**kw)
            arrays.append(mf._eri)
            geometries.append(mf.mol.atom_coords().copy())
            return e
        # Force the ordinary fallback path to inspect all 25 kernel calls.
        def fallback(ref,cores,*args):
            return [None]*len(cores)
        with patch.dict(run.__globals__,_field_batch=fallback), patch.object(hf.SCF,"kernel",capture):
            result=run(dict(atoms=water,basis="sto-3g",wavelengthsNM=[532.,785.]))
        self.assertEqual(len(arrays),25)
        self.assertEqual(result["scfCalls"],25)
        self.assertIsNotNone(arrays[0])
        for i in range(1,19):
            self.assertIs(arrays[0],arrays[i])
            np.testing.assert_array_equal(geometries[0],geometries[i])
        for i in range(19,25):
            self.assertIsNot(arrays[0],arrays[i])
            self.assertFalse(np.array_equal(geometries[0],geometries[i]))
        self.assertLess(result["alphaRelativeMismatch"],.005)
        fast=run(dict(atoms=water,basis="sto-3g",wavelengthsNM=[532.,785.]))
        self.assertEqual(fast["fieldSCF"]["method"],"batchedRHF")
        self.assertEqual(fast["ramanSCF"]["acceleratedDisplacements"],6)
        self.assertEqual(result["dynamic"],fast["dynamic"])
        np.testing.assert_allclose(result["alphaAU"],fast["alphaAU"],rtol=0,atol=1.e-6)
        np.testing.assert_allclose(result["betaAU"],fast["betaAU"],rtol=0,atol=.001)
        for a,b in zip(result["lines"],fast["lines"],strict=True):
            self.assertEqual(a["frequency"],b["frequency"])
            np.testing.assert_allclose(a["tensorA2perSqrtU"],b["tensorA2perSqrtU"],rtol=0,atol=1.e-7)
            self.assertAlmostEqual(a["activityA4perU"],b["activityA4perU"],delta=1.e-5)

    def test_packed_response_map(self):
        from pyscf import ao2mo
        rng=np.random.default_rng(164)
        for n in (3,7,19):
            i,j=np.tril_indices(n)
            p=len(i)
            for index in run.__globals__["_small_pair_indices"](n):
                self.assertFalse(index.flags.writeable)
            for _ in range(2):
                eri=rng.normal(size=p*(p+1)//2)
                mat=rng.normal(size=(n,n))
                dm=mat+mat.T
                full=ao2mo.restore(1,eri,n)
                ref=np.einsum("ijkl,kl->ij",full,dm)-.5*np.einsum("ikjl,kl->ij",full,dm)
                op=run.__globals__["_response_charge"](None,eri,n,0)
                np.testing.assert_allclose(op@(dm[i,j]*np.where(i==j,1.,2.)),ref[i,j],rtol=0,atol=5.e-13)

    def test_direct_scf_no_incore_request(self):
        source=hf.SCF.kernel
        calls=[]
        def capture(mf,*a,**kw):
            e=source(mf,*a,**kw)
            calls.append(mf._eri)
            return e
        with patch.object(hf.SCF,"_is_mem_enough",return_value=False), \
                patch.object(hf.SCF,"kernel",capture):
            result=run(dict(atoms=water,basis="sto-3g",raman=False,wavelengthsNM=[]))
        self.assertEqual(calls,[None]*19)
        self.assertLess(result["alphaRelativeMismatch"],.005)
        self.assertEqual(result["dynamic"],[])


if __name__=="__main__":
    unittest.main()
