"""Molecular state searches share only immutable spatial ERIs."""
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
api=runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"electronic.py"))
Molecule,States=api["Molecule"],api["States"]


def nitrogen(distance=1.1):
    return Molecule([dict(el="N",x=0.,y=0.,z=z) for z in (0.,distance)])


class SharedIntegralsTest(unittest.TestCase):
    def test_spin_search_and_readonly(self):
        system=nitrogen()
        states=system.search_electronic_states([1,3],["minao","atom"],False)
        self.assertEqual(len(states.scfs),4)
        eri=states.scfs[0]._eri
        self.assertIsNotNone(eri)
        self.assertTrue(all(mf._eri is eri for mf in states.scfs.values()))
        with self.assertRaises(ValueError):
            eri[0]=0.
        for i,row in enumerate(states.rows):
            # Independent searches do not borrow the previous search's state.
            cold=system.search_electronic_states([row["multiplicity"]],row["initialGuess"],False)
            self.assertIsNot(cold.scfs[0]._eri,eri)
            self.assertAlmostEqual(row["energyHa"],cold.rows[0]["energyHa"],places=11)
            np.testing.assert_allclose(states.scfs[i].make_rdm1(),cold.scfs[0].make_rdm1(),
                                       atol=1e-10,rtol=0.)

    def test_geometry_and_basis_guard(self):
        system=nitrogen()
        cache={}
        moved=nitrogen(1.35)
        changed=Molecule(system.input["atoms"],basis="3-21g")
        for molecule in (system,moved,changed):
            states=States(molecule,dict(xc=None,max_cycles=80,stability=False))
            states.solve(molecule.build(1),"minao",_integrals=cache)
            self.assertTrue(states.rows[0]["converged"])
        self.assertEqual(len(cache),3)

    def test_hybrid_multiple_guesses(self):
        system=nitrogen()
        states=system.search_electronic_states([1],["minao","1e"],False,xc="PBE0")
        cold=system.search_electronic_states([1],"1e",False,xc="PBE0")
        self.assertEqual(len(states.scfs),2)
        self.assertIsNotNone(states.scfs[0]._eri)
        self.assertIs(states.scfs[0]._eri,states.scfs[1]._eri)
        self.assertAlmostEqual(states.rows[1]["energyHa"],cold.rows[0]["energyHa"],places=10)
        np.testing.assert_allclose(states.scfs[1].make_rdm1(),cold.scfs[0].make_rdm1(),
                                   atol=1e-9,rtol=0.)

    def test_direct_scf_no_materialization(self):
        with patch.object(hf.SCF,"_is_mem_enough",return_value=False):
            states=nitrogen().search_electronic_states([1],["minao","1e"],False)
        self.assertEqual(len(states.scfs),2)
        self.assertTrue(all(mf._eri is None for mf in states.scfs.values()))

    def test_no_cache_for_failed_scf(self):
        system=nitrogen()
        cache={}
        states=States(system,dict(xc=None,max_cycles=1,stability=False))
        states.solve(system.build(1),"minao",_integrals=cache)
        self.assertFalse(states.rows[0]["converged"])
        self.assertFalse(cache)


if __name__=="__main__":
    unittest.main()
