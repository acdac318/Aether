"""Verify optional full MP2 point reuse against the independently solved stencil."""
import json
import os
from pathlib import Path
import runpy
import statistics
import sys
import time
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
             "OMP_THREAD_LIMIT","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np
from pyscf import lib

lib.num_threads(1)
ROOT=Path(__file__).resolve().parents[1]
module=runpy.run_path(str(ROOT/"bridge/mp2_derivatives.py"))
calculate=module["calculate"]


def job(symbols,coordinates):
    atoms=[dict(el=el,x=x,y=y,z=z) for el,(x,y,z) in zip(symbols,coordinates,strict=True)]
    return dict(kind="mp2Derivatives",molecule=dict(atoms=atoms,basis="sto-3g"),
                threads=1,cartesianSymmetry=True)


def methane():
    return job(["C"]+["H"]*4,[(0,0,0)]+[(s*.63,t*.63,s*t*.63) for s in (-1,1) for t in (-1,1)])


def water():
    return job(["O","H","H"],[(0,0,0),(-.76,0,.59),(.76,0,.59)])


def small():
    return dict(job(["H","H"],[(0,0,-.37),(0,0,.37)]),
                coordinates=[dict(atom=i,axis="z") for i in range(2)])


class PointReuse(unittest.TestCase):
    def test_exact_rotation_and_independent_control(self):
        j=dict(water(),coordinates=[dict(atom=i,axis=a) for i,a in ((0,"y"),(1,"x"),(2,"x"))])
        slow=calculate(j)
        fast=calculate(dict(j,reuseSymmetryPoints=True))
        json.dumps(fast,allow_nan=False)
        self.assertTrue(slow["converged"] and fast["converged"])
        self.assertEqual(slow["work"]["mp2Evaluations"],13)
        w=fast["work"]
        self.assertGreater(w["symmetryPoints"]["reused"],0)
        self.assertEqual(w["mp2Evaluations"]+w["symmetryPoints"]["reused"],13)
        self.assertLess(w["scfCycles"],slow["work"]["scfCycles"])
        self.assertLessEqual(w["symmetryPoints"]["maxProjectorError"],w["cartesianSymmetry"]["stateLimit"])
        self.assertEqual(fast["energyHa"],slow["energyHa"])
        np.testing.assert_allclose(fast["hessianHaBohr2"],slow["hessianHaBohr2"],rtol=0,atol=1e-8)
        np.testing.assert_allclose(fast["convergence"]["energyDiagonalHaBohr2"],
                                   slow["convergence"]["energyDiagonalHaBohr2"],rtol=0,atol=1e-7)
        self.assertEqual(fast["physicalConvergence"],"unresolved")

    def test_bad_image_cannot_supply_a_gradient_or_energy(self):
        images=module["_GradientImages"]
        original=images.point
        def altered(self,key,label,mol):
            if key in self.pending:
                # Inject an inconsistent source energy into a real matched
                # displacement. Check the target is solved from scratch.
                *data,state=self.pending[key]
                self.pending[key]=(*data,(*state[:2],state[2]+1e-4,*state[3:]))
            return original(self,key,label,mol)
        with patch.object(images,"point",altered):
            out=calculate(dict(small(),reuseSymmetryPoints=True))
        w=out["work"]
        self.assertGreater(w["symmetryPoints"]["fallback"],0)
        self.assertEqual(w["symmetryPoints"]["reused"],0)
        self.assertEqual((w["mp2Evaluations"],w["gradientEvaluations"]),(9,9))
        self.assertTrue(out["converged"])

    def test_distinct_basis_blocks_atom_exchange(self):
        j=small()
        j["molecule"]["atomBasis"]={"1":"6-31g"}
        w=calculate(dict(j,reuseSymmetryPoints=True))["work"]
        self.assertEqual(w["symmetryPoints"]["checked"],0)
        self.assertEqual(w["mp2Evaluations"],9)

    def test_no_rounding_to_restore_symmetry(self):
        j=water()
        j["molecule"]["atoms"][1]["x"]+=1e-12
        j["coordinates"]=[dict(atom=i,axis="x") for i in (1,2)]
        w=calculate(dict(j,reuseSymmetryPoints=True))["work"]
        self.assertEqual(w["symmetryPoints"]["reused"],0)
        self.assertEqual(w["mp2Evaluations"],9)

    def test_explicit_control(self):
        for extra in (dict(reuseSymmetryPoints=1),dict(reuseSymmetryPoints=True,reuseDensity=False),
                      dict(reuseSymmetryPoints=True,cartesianSymmetry=False)):
            with self.assertRaises(ValueError):
                calculate(dict(small(),**extra))


def benchmark():
    raw=[[],[]]
    request=methane()
    for r in range(3):
        result=[None,None]
        for arm in ((0,1) if r%2==0 else (1,0)):
            plan=dict(request,reuseSymmetryPoints=True) if arm else request
            start=time.perf_counter()
            result[arm]=calculate(plan)
            raw[arm].append(time.perf_counter()-start)
        a,b=result
        assert a["converged"] and b["converged"]
        def difference(key):
            return float(np.max(np.abs(np.asarray(a[key])-np.asarray(b[key]))))
        diag="energyDiagonalHaBohr2"
        report={"energies":[x["work"]["mp2Evaluations"] for x in result],
                "gradients":[x["work"]["gradientEvaluations"] for x in result],
                "cycles":[x["work"]["scfCycles"] for x in result],
                "hessianDelta":difference("hessianHaBohr2"),"energyDelta":difference("energyHa"),
                "diagonalDelta":float(np.max(np.abs(np.subtract(a["convergence"][diag],b["convergence"][diag])))),
                "audit":b["work"]["symmetryPoints"]}
        print(json.dumps(report,allow_nan=False),flush=True)
    slow,fast=map(statistics.median,raw)
    print(json.dumps(dict(seconds=raw,medians=[slow,fast],ratio=slow/fast)))


if __name__=="__main__":
    if sys.argv[1:]==["--benchmark"]:
        benchmark()
    else:
        unittest.main()
