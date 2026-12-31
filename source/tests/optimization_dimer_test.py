"""RHF dimer metric guards, covariance and accepted-step accounting."""
import os
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, gto, scf
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
check = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]
atoms = [("F", (0.,0.,0.)), ("H", (.94,.06,.02)),
         ("F", (2.73,.05,.1)), ("H", (2.98,.08,1.01))]


def metric(points=atoms, force=0., **options):
    mol = gto.M(atom=points,basis="sto-3g",verbose=0)
    reference = dict(mol=mol,converged=True,mo_occ=np.array([2,0]),mo_energy=np.array([-.4,.2]))
    info = {}
    with patch.dict(os.environ,AETHER_OPT_METRIC="auto"):
        inv = jobs["_bond_metric"](mol,np.full(3*len(points),force),
            dimer_ref=SimpleNamespace(**{**reference,**options}), info=info)
    return inv, info.get("metric")


class DimerTests(unittest.TestCase):
    def test_rigid_modes_and_covariance(self):
        inv, label = metric()
        self.assertEqual(label,"dimer")
        w = np.linalg.eigvalsh(inv)
        self.assertGreater(w.min(),0)
        # Two linear fragments. The longitudinal directions remain stiff.
        np.testing.assert_allclose(w, [1.,1.]+[25.]*10, atol=1e-10)
        order = [3,1,0,2]
        rot = np.array([[.6,0.,.8],[0.,1.,0.],[-.8,0.,.6]])
        transformed = [(atoms[i][0],rot@atoms[i][1]+[3.,-1.,2.]) for i in order]
        v, label = metric(transformed)
        self.assertEqual(label,"dimer")
        t = np.kron(np.eye(4)[order],rot)
        np.testing.assert_allclose(v,t@inv@t.T,atol=1e-10)

    def test_rejects_out_of_domain(self):
        for kw in (dict(force=1.),dict(converged=False),dict(mo_occ=np.array([1,1])),
                   dict(mo_energy=np.array([0.,1e-8]))):
            self.assertIsNone(metric(**kw)[0])
        for points in (atoms[:2]+[(e,np.array(x)+[3,0,0]) for e,x in atoms[2:]],
                       [atoms[0],("H",(-.95,0,0))]+atoms[2:],
                       [atoms[0],("H",(1.3,0,0))]+atoms[2:],
                       atoms+[("He",(6,0,0))],
                       atoms[:2]+[("N",(2.91,.06,0.)),("H",(3.31,.98,.05)),
                                  ("H",(3.27,-.4,.84)),("H",(3.23,-.51,-.75))]):
            self.assertIsNone(metric(points)[0])

    def test_roundoff_never_overrides_cartesian_force_limit(self):
        x0 = np.zeros(12)
        chart = lambda q:(q,np.eye(12))
        def run(gradient,ulps):
            accepted = []
            def evaluate(x):
                if not x.any():
                    return -150.,2.e-7*np.eye(12)[0]
                return -150.+ulps*np.spacing(150.),gradient*np.eye(12)[0]
            jobs["_relax_fragments"](chart,x0,evaluate,accepted.append,1,1.e-7,
                                     groups=((0,1),(2,3)))
            return len(accepted)
        self.assertEqual(run(-3.e-8,7),1)
        self.assertEqual(run(-1.1e-7,7),0)
        self.assertEqual(run(-3.e-8,32),0)

    def test_chart_jacobian(self):
        # One and two hydrogens in either fragment, including reversed labels.
        for first in (1,2):
            for second in (1,2):
                xyz = np.array([[0.,0.,0.],[1.8,.04,-.03],[-.44,1.74,.1],
                                [5.3,.25,-.1],[6.05,.15,1.5],[6.24,.37,-1.63]])
                x = np.concatenate((xyz[:first+1],xyz[3:4+second]))
                groups = [list(range(first+1)),list(range(first+1,len(x)))]
                chart = jobs["_fragment_chart"](x,groups)
                np.testing.assert_array_equal(chart(np.zeros(x.size))[0],x.ravel())
                for q in (np.zeros(x.size),np.linspace(-.16,.21,x.size)):
                    _,jac = chart(q)
                    self.assertEqual(np.linalg.matrix_rank(jac),x.size)
                    fd = np.column_stack([(chart(q+p)[0]-chart(q-p)[0])/2.e-5
                                          for p in np.eye(x.size)*1.e-5])
                    np.testing.assert_allclose(jac,fd,atol=2.e-9,rtol=0.)

    @unittest.skipUnless(np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "dimer path")
    def test_chart_exit_respects_budget(self):
        q = dict(method="rhf",basis="sto-3g",charge=0,multiplicity=1,cores=1,
                 pyscf=dict(convTol=1e-11,optSteps=1),memoryMB=512,task="opt",
                 atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in atoms])
        context = jobs["optimize"].__globals__
        original = context["_relax_fragments"]
        def limited(chart,x,evaluate,accept,max_steps,tol,**kw):
            # Leave the chart immediately after the first accepted point.
            steps = []
            def save(y):
                accept(y)
                steps.append(y)
            return original(lambda p: None if steps else chart(p),x,evaluate,save,max_steps,tol,**kw)
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC="auto",
                AETHER_RHF_DIMER_OPT="auto"), patch.dict(context,_relax_fragments=limited):
            with self.assertRaisesRegex(RuntimeError,"step limit"):
                jobs["run"](q,verbose=0)
            q["pyscf"]["optSteps"] = 60
            r = jobs["run"](q,verbose=0)
            opt = r["execution"]["optimization"]
            self.assertEqual(opt["cartesianRestart"],1)
            self.assertEqual(opt["evaluations"],r["execution"]["scfCalls"])
            self.assertEqual(check(q,r),"")
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC="auto",
                AETHER_RHF_DIMER_OPT="cartesian"):
            ref = jobs["run"](q,verbose=0)
        self.assertNotIn("coordinates",ref["execution"]["optimization"])
        self.assertLess(abs(ref["energy"]-r["energy"]),1.e-7)

    def test_optimize_and_recheck(self):
        q = dict(method="rhf",basis="sto-3g",charge=0,multiplicity=1,cores=1,
                 pyscf=dict(convTol=1e-10),memoryMB=512,task="opt",
                 atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in atoms])
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_OPT_METRIC="auto",AETHER_RHF_DIMER_OPT="auto"):
            result = jobs["run"](q,verbose=0)
            info = result["execution"]["optimization"]
            self.assertEqual(info["metric"],"dimer" if np.lib.NumpyVersion(scipy.__version__) >= "1.12.0" else "identity")
            if info["metric"]=="dimer":
                self.assertEqual(info["coordinates"],"flexible-dimer")
            self.assertEqual(info["evaluations"],result["execution"]["scfCalls"])
            self.assertEqual(check(q,result),"")
            cold = scf.RHF(gto.M(atom=[(p["el"],[p[d] for d in "xyz"]) for p in result["atoms"]],
                              basis=q["basis"],verbose=0))
            cold.chkfile = None
            cold.conv_tol = 1.e-12
            cold.kernel()
            self.assertTrue(cold.converged)
            self.assertLess(abs(cold.e_tot-result["energy"]),1e-9)
            self.assertLessEqual(abs(cold.nuc_grad_method().kernel()).max(),3e-5)
            info["rejected"] += 1
            self.assertIn("counts",check(q,result))
            del info["rejected"]
            self.assertEqual(check(q,result),"")


if __name__ == "__main__":
    unittest.main()
