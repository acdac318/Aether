"""Molecular study paths never depend on the PySCF temporary HDF5 checkpoint."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

from pyscf.scf import hf

BRIDGE=Path(__file__).resolve().parents[1]/"bridge"
water=[dict(el=el,x=0.,y=y,z=z) for el,y,z in
       (("O",0.,0.),("H",.757,.586),("H",-.757,.586))]


class StudyCheckpointTest(unittest.TestCase):
    def run_study(self,module,spec,*args):
        compute=runpy.run_path(str(BRIDGE/module))["calculate"]
        with patch.object(hf.chkfile,"save_mol",side_effect=AssertionError("automatic molecule dump")), \
                patch.object(hf.SCF,"dump_chk",side_effect=AssertionError("automatic iteration dump")), \
                patch.object(hf,"kernel",wraps=hf.kernel) as calls:
            result=compute(spec,*args)
        return result,calls.call_count

    def test_isotope_displacements(self):
        spec=dict(kind="ISOTOPE",atoms=water,sites=[2],basis="sto-3g",optimize=False,neo=False,cores=1)
        with patch.dict(os.environ,AETHER_IR_RESPONSE="on"):
            analytic,count=self.run_study("isotope_pcet.py",spec)
        self.assertEqual(count,1)
        self.assertEqual(analytic["harmonic"]["dipoleDerivative"],"analytic-CPHF")
        self.assertLess(analytic["harmonic"]["deltaZpeHa"],0.)
        with patch.dict(os.environ,AETHER_IR_RESPONSE="off"):
            out,count=self.run_study("isotope_pcet.py",spec)
        self.assertEqual(out["harmonic"]["dipoleDerivative"],"central-cartesian")
        self.assertEqual(count,1+6*len(water))
        self.assertLess(out["harmonic"]["deltaZpeHa"],0.)

    def test_ir_and_nmr(self):
        controls=dict(atoms=water,basis="sto-3g",method="rhf",cores=1)
        with patch.dict(os.environ,AETHER_IR_RESPONSE="on"):
            analytic,count=self.run_study("theory.py",dict(controls,kind="IR"))
        self.assertEqual(count,1)
        self.assertEqual(analytic["dipoleDerivative"],"analytic-CPHF")
        self.assertEqual(len(analytic["modes"]),3)
        with patch.dict(os.environ,AETHER_IR_RESPONSE="off"):
            ir,count=self.run_study("theory.py",dict(controls,kind="IR"))
        self.assertEqual(ir["dipoleDerivative"],"central-normal")
        self.assertEqual(len(ir["modes"]),3)
        self.assertEqual(count,1+2*len(ir["modes"]))
        nmr,count=self.run_study("theory.py",dict(controls,kind="NMR"))
        self.assertEqual(count,1)
        self.assertEqual(len(nmr["shieldings"]),3)

    def test_excited_state_line_search(self):
        spec=dict(kind="TDA",atoms=[dict(el="H",x=0.,y=0.,z=z) for z in (0.,.74)],
                  basis="6-31g",roots=3,root=1,steps=1,track=True,cores=1)
        out,count=self.run_study("theory.py",spec,True)
        self.assertGreater(count,1)
        self.assertFalse(out["converged"])
        self.assertNotIn("verticalEmissionEV",out)

    def test_adaptive_grid_live_solver(self):
        spec=dict(kind="targetGrid",task="minimum",atoms=[dict(el="N",x=0.,y=0.,z=z) for z in (0.,1.1)],
                  method="RHF",basis="sto-3g",cores=1,charge=0,bond=[1,2],startA=1.,endA=1.2,
                  count=5,maxPoints=5,curvatureEVPerA2=500.,toleranceEV=.01,audit=True)
        out,count=self.run_study("target_grid.py",spec)
        self.assertEqual(count,5)
        self.assertEqual(out["actualElectronicCalls"],count)


if __name__=="__main__":
    unittest.main()
