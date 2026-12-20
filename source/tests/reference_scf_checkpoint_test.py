"""SCF checkpoint policy in CI, DMRG, local relaxation and solvent-response paths."""
from pathlib import Path
import json
import os
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np
from pyscf import lib
from pyscf.scf import hf

ROOT=Path(__file__).resolve().parents[1]


def load(name):
    with patch.object(sys,"path",sys.path.copy()):
        return runpy.run_path(str(ROOT/"bridge"/name))


class ReferenceCheckpointTest(unittest.TestCase):
    def setUp(self):
        lib.num_threads(1)
        for obj,attr in [(hf.chkfile,"save_mol"),(hf.SCF,"dump_chk")]:
            guard=patch.object(obj,attr,side_effect=AssertionError("Unnecessary automatic SCF dump"))
            guard.start()
            self.addCleanup(guard.stop)

    def test_selected_reference_spin_sectors(self):
        calculate=load("selected_ci.py")["calculate"]
        n2=json.loads((ROOT/"examples/selected-ci.json").read_bytes())
        r=calculate(dict(n2,selectionThresholdHa=.0005,pt2ThresholdHa=0.))
        self.assertEqual(r["reference"],"RHF")
        self.assertLess(abs(r["correctedErrorHa"]),1e-6)
        h3=[dict(el="H",x=x,y=0,z=0) for x in (-1.1,0.,.8)]
        r=calculate(dict(kind="selectedCI",variant="cipsi",activeElectrons=3,activeOrbitals=3,
                         multiplicity=2,atoms=h3,selectionThresholdHa=0.,compareCASCI=True,cores=1))
        self.assertEqual(r["reference"],"ROHF")
        self.assertAlmostEqual(r["spinSquared"],.75,places=9)

    def test_dmrg_scf_and_nevpt2(self):
        spec=json.loads((ROOT/"examples/dmrg-scf.json").read_bytes())
        result=load("dmrg.py")["calculate"](spec)
        self.assertTrue(result["converged"])
        self.assertAlmostEqual(result["details"]["nevpt2EnergyHa"],-7.99741883936,delta=1.e-6)

    def test_qmmm_relaxation_keeps_state(self):
        evaluate=load("relax.py")["pyscf_eval"]
        p=dict(method="HF",atoms=[["O"],["H"],["H"]],multiplicity=1,charge=0,
               workerMiB=1024,basis="sto-3g",charges=[[.1,0.,0.,4.]])
        x=np.array([[0.,0.,0.],[0.,.757,.586],[0.,-.757,.586]])
        previous=Path.cwd()
        with tempfile.TemporaryDirectory() as folder:
            try:
                os.chdir(folder)
                e,g,_,files=evaluate(p,x,None,None,1)
                self.assertEqual(files,["state.npz"])
                with np.load("state.npz",allow_pickle=False) as arrays:
                    self.assertEqual(set(arrays.files),{"dm","alpha","beta"})
                after,grad,overlap,_=evaluate(p,x,x,Path(folder),1)
                self.assertAlmostEqual(e,after,places=9)
                np.testing.assert_allclose(grad,g,atol=1.e-6,rtol=0.)
                self.assertGreater(overlap,.999999)
            finally:
                os.chdir(previous)

    def test_solvated_excitation(self):
        atoms=[dict(el=el,x=0.,y=y,z=z) for el,y,z in
               (("O",0.,0.),("H",.757,.586),("H",-.757,.586))]
        spec=dict(kind="ddCOSMO",method="rhf",atoms=atoms,basis="sto-3g",
                  memoryMB=1024,charge=0,epsilon=78.4,roots=1)
        out=load("campaign.py")["compute"](spec)
        self.assertGreater(out["states"][0]["excitationEV"],0.)
        self.assertEqual(out["epsilonStatic"],78.4)


if __name__=="__main__":
    unittest.main()
