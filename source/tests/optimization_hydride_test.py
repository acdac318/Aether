"""Local UHF preconditioning and bounded full-path timing regressions."""
from pathlib import Path
import os, runpy, tempfile, unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
from pyscf import gto, scf, lib
import scipy

root = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(root / "bridge/study_api.py"))
jobs = api["module"]("jobs")
water = dict(kind="pyscf", method="uhf", basis="sto-3g", task="opt",
    atoms=[dict(el=e, x=0., y=y, z=z) for e,y,z in
           [("O",0.,0.), ("H",.83,.53), ("H",-.78,.64)]],
    charge=1, multiplicity=2, cores=1, memoryMB=512, pyscf=dict(convTol=1e-10))


class HydrideOptimization(unittest.TestCase):
    def test_path_and_independent_state(self):
        q = dict(water)
        q.pop("kind")
        with lib.with_omp_threads(1):
            with patch.dict(os.environ, AETHER_OPT_METRIC="identity"):
                base = jobs["run"](q, verbose=0)
            with patch.dict(os.environ, AETHER_OPT_METRIC="auto"):
                opt = jobs["run"](q, verbose=0)
            metric = opt["execution"]["optimization"]["metric"]
            self.assertEqual(metric,"bond" if np.lib.NumpyVersion(scipy.__version__) >= "1.12.0" else "identity")
            self.assertLess(abs(opt["energy"]-base["energy"]),1.e-8)
            self.assertLess(abs(opt["spinSquare"]-base["spinSquare"]),1.e-5)
            self.assertLessEqual(opt["maxGradientHaBohr"],3.e-5)
            mol = gto.M(atom=[(a["el"],[a[k] for k in "xyz"]) for a in opt["atoms"]],
                        charge=1, spin=1, basis=q["basis"], verbose=0)
            ref = scf.UHF(mol)
            ref.chkfile = None
            ref.conv_tol = 1.e-12
            ref.kernel()
            self.assertTrue(ref.converged)
            self.assertLess(abs(ref.e_tot-opt["energy"]),1.e-9)
            self.assertLess(abs(ref.spin_square()[0]-opt["spinSquare"]),1.e-5)
            self.assertLessEqual(abs(ref.nuc_grad_method().kernel()).max(),3.e-5)
            for i,s in enumerate(("alpha","beta")):
                self.assertEqual(ref.mo_occ[i].tolist(), [o["occupation"] for o in opt["orbitals"] if o["spin"]==s])

    def test_reject_risky_reference(self):
        eligible = jobs["_hydride_reference"]
        for atoms,spin,s2,gap,accept in [
                ([1,8,1],1,.76,.4,True), ([1,6,1],2,2.01,.3,True),
                ([1,8,1],0,.01,.4,False), ([1,8,1],1,.76,1.e-6,False),
                ([1,8,1],1,.92,.4,False), ([1,8,1],1,float("nan"),.4,False),
                ([1,8,8],1,.76,.4,False), ([7,8],1,.75,.4,False)]:
            mf = SimpleNamespace(mol=SimpleNamespace(spin=spin,atom_charges=lambda:np.array(atoms)),
                mo_occ=np.array([[1,0],[1,0]]),mo_energy=np.array([[0,gap],[0,.5]]),
                spin_square=lambda:(s2,2.),converged=True)
            self.assertEqual(eligible(mf),accept)

    def test_summarized_history(self):
        ex = dict(scfCalls=35,stages=[])
        for n in range(35):
            jobs["_record_stage"](ex,dict(cycles=n,seconds=n/4.))
        self.assertEqual(len(ex["stages"]),24)
        self.assertEqual(ex["priorStages"],dict(count=11,cycles=55,seconds=13.75))
        with tempfile.TemporaryDirectory() as tmp:
            study = api["Study"]("local", tmp)
            def worker(*_):
                return dict(converged=True,energyHa=-1.,execution=ex)
            with patch.dict(study.resume.__globals__,_worker=worker):
                result = study.run(dict(water,task="sp"))
                self.assertEqual(result["status"],"complete",result)
                self.assertEqual(study.timing()["recordedCycles"],sum(range(35)))
                self.assertEqual(result["timing"]["scfSeconds"],sum(range(35))/4.)
                self.assertEqual(result["timing"]["summarizedStages"],11)
                ex["priorStages"]["cycles"] = -1
                bad = study.run(dict(water,task="sp",basis="6-31g"))
                self.assertEqual(bad["status"],"failed")
                self.assertIn("Invalid earlier SCF timing",bad["error"])


if __name__ == "__main__":
    unittest.main()
