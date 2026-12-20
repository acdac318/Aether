"""Verify that independent SCFs reuse AO data only for exactly matching grids."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np
from pyscf import dft,gto,lib
from pyscf.dft import numint
from pyscf.scf import hf

lib.num_threads(1)
bridge=Path(__file__).resolve().parents[1]/"bridge"
scf=runpy.run_path(str(bridge/"aether_scf.py"))
Molecule=runpy.run_path(str(bridge/"electronic.py"))["Molecule"]


def solver(distance=1.2):
    mol=gto.M(atom=f"N 0 0 0; N 0 0 {distance}",basis="sto-3g",verbose=0,max_memory=1024)
    mf=dft.RKS(mol,xc="PBE0")
    mf.grids.level=0
    mf.chkfile=None
    return mf


class SharedGridTest(unittest.TestCase):
    def test_equal_tiles_and_changed_grid(self):
        source=solver()
        shared={}
        scf["grid_kernel"](source,shared=shared)
        self.assertIn("tiles",shared)
        self.assertTrue(source.converged)
        for field in ("same","coords","weights","non0tab","geometry","memory","cutoff","deriv","basis"):
            with self.subTest(field=field):
                mf=solver(1.22 if field=="geometry" else 1.2)
                mf.grids.build(with_non0tab=True)
                if field in ("coords","weights","non0tab"):
                    a=getattr(mf.grids,field)
                    a.flat[0]=0 if a.flat[0]!=0 else 1
                if field=="memory":
                    mf.max_memory=1
                if field=="cutoff":
                    mf.grids.cutoff*=.1
                if field=="basis":
                    # Same AO count and grid, different primitive exponent.
                    mf.mol._env[mf.mol._bas[0,gto.PTR_EXP]]*=1.02
                cache=scf["GridCache"](mf,shared.copy())
                for _ in cache.blocks(mf.mol,mf.grids,mf.mol.nao,0 if field=="deriv" else 1):
                    pass
                self.assertEqual(cache.hits,int(field=="same"))
                if field=="memory":
                    self.assertIsNone(cache.cache)

    def test_donor_mutations_never_reach_next_solver(self):
        source=solver()
        shared={}
        scf["grid_kernel"](source,shared=shared)
        source.grids.weights.fill(0.)
        source.grids.coords.fill(1.)
        source.grids.non0tab.fill(0)
        receiver=solver()
        original=numint.NumInt.eval_ao
        with patch.object(numint.NumInt,"eval_ao",staticmethod(
                lambda *args,**kwargs: self.fail("Identical grid evaluated again"))):
            scf["grid_kernel"](receiver,shared=shared)
        self.assertIs(numint.NumInt.eval_ao,original)
        self.assertTrue(receiver.converged)
        self.assertEqual(source.e_tot,receiver.e_tot)
        np.testing.assert_array_equal(source.make_rdm1(),receiver.make_rdm1())

    def test_exception_restores_integrator(self):
        mf=solver()
        original=mf._numint
        shared={}
        scf["grid_kernel"](solver(),shared=shared)
        self.assertIn("tiles",shared)
        with patch.object(mf,"kernel",side_effect=TimeoutError()):
            with self.assertRaises(TimeoutError):
                scf["grid_kernel"](mf,shared=shared)
        self.assertIs(mf._numint,original)
        self.assertFalse(shared)

    def test_failed_solver_cannot_donate(self):
        mf=solver()
        mf.max_cycle=1
        shared={}
        scf["grid_kernel"](mf,shared=shared)
        self.assertFalse(mf.converged)
        self.assertFalse(shared)

    def test_direct_and_unrestricted(self):
        system=Molecule([dict(el="N",x=0.,y=0.,z=z) for z in (0.,1.2)])
        calls=0
        original=numint.NumInt.eval_ao
        def count(*args,**kwargs):
            nonlocal calls
            calls+=1
            return original(*args,**kwargs)
        with patch.object(hf.SCF,"_is_mem_enough",return_value=False):
            with patch.object(numint.NumInt,"eval_ao",staticmethod(count)):
                states=system.search_electronic_states([1,3],"minao",False,xc="PBE0")
            self.assertEqual(len(states.scfs),2)
            self.assertTrue(all(mf._eri is None for mf in states.scfs.values()))
            self.assertLess(calls,sum(mf.cycles for mf in states.scfs.values()))
            cold=system.search_electronic_states([3],"minao",False,xc="PBE0")
        self.assertAlmostEqual(cold.rows[0]["energyHa"],states.rows[1]["energyHa"],places=10)
        np.testing.assert_allclose(states.scfs[1].make_rdm1(),cold.scfs[0].make_rdm1(),
                                   rtol=0.,atol=1.e-9)


if __name__=="__main__":
    unittest.main()
