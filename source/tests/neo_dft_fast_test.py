"""NEO-DFT predictor tests. Pass --benchmark to compare fresh full solves."""
from pathlib import Path
import runpy
import sys
import os
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(ROOT / "bridge/theory.py"))["calculate"]


def case(name="H2O", basis="sto-3g", kind="NEO-DFT"):
    data = [("O", 0., 0.), ("H", .757, .586), ("H", -.757, .586)]
    if name == "LiH":
        data = [("Li", 0., 0.), ("H", 0., 1.5957)]
    isotope = "D" if name == "D2O" else "H"
    return dict(kind=kind, method="pbe0", basis=basis, cores=1, memoryMB=3072,
                maxCycle=150, epc="mass-epc17-2" if isotope == "D" else "epc17-2",
                nuclei=[dict(atom=i, isotope=isotope) for i in range(2, len(data)+1)],
                atoms=[dict(el=z, x=0., y=y, z=r) for z, y, r in data])


class PredictorTest(unittest.TestCase):
    def test_auto_no_epc_coupled_and_fallback(self):
        from pyscf import __version__
        if __version__!="2.15.1":
            self.skipTest("Automatic route has a version guard")
        spec=dict(case("LiH",kind="NEO-TDDFT"),epc="none",roots=3)
        scope=calculate.__globals__["_engine"]("multicomponent.py")["mean_field"].__globals__
        with patch.dict(os.environ,AETHER_NEO_AUTO_KS="1"):
            control=calculate(dict(spec,neoDftSolver="standard"),advanced=True)
            auto=calculate(spec,advanced=True)
            self.assertEqual(auto["neoDftSolver"],"joint-verified")
            self.assertEqual([a["stage"] for a in auto["trace"]],["joint-predictor","full-verification"])
            self.assertEqual(auto["epFunctional"],"none")
            self.assertAlmostEqual(auto["energyHa"],control["energyHa"],delta=2e-10)
            for a,b in zip(auto["states"],control["states"],strict=True):
                self.assertAlmostEqual(a["excitationEV"],b["excitationEV"],delta=1e-7)
                self.assertLess(a["residualHa"],1e-8)
            seed=scope["_joint_seed"]
            def corrupt(*args,**kwargs):
                result=seed(*args,**kwargs)
                result[2]["energyHa"]+=.001
                return result
            with patch.dict(scope,_joint_seed=corrupt):
                retry=calculate(dict(spec,neoDftSolver="auto"),advanced=True)
            self.assertEqual(retry.pop("neoDftSolver"),"standard-fallback")
            self.assertEqual(retry,control)

    def test_auto_epc_matches_explicit_verified(self):
        from pyscf import __version__
        if __version__!="2.15.1":
            self.skipTest("Automatic route has a version guard")
        spec=case("LiH")
        with patch.dict(os.environ,AETHER_NEO_AUTO_KS="1"):
            trial=calculate(dict(spec,neoDftSolver="auto"),advanced=True)
            self.assertEqual(trial["neoDftSolver"],"semi-verified")
            self.assertEqual(trial,calculate(dict(spec,neoDftSolver="semi"),advanced=True))

    def test_complete_water_job(self):
        spec = case()
        baseline = calculate(dict(spec, neoDftSolver="standard"), advanced=True)
        result = calculate(dict(spec, neoDftSolver="semi"), advanced=True)
        self.assertNotIn("neoDftSolver", baseline)
        self.assertEqual(result["neoDftSolver"], "semi-verified")
        self.assertAlmostEqual(result["clampedEnergyHa"], baseline["clampedEnergyHa"], delta=2e-10)
        self.assertAlmostEqual(result["energyHa"], baseline["energyHa"], delta=2e-10)
        self.assertAlmostEqual(result["energyHa"], sum(result["components"].values()), delta=1e-10)
        for a, b in zip(result["nuclei"], baseline["nuclei"], strict=True):
            self.assertAlmostEqual(a["rmsA"], b["rmsA"], delta=1e-7)
        first, last = result["trace"]
        self.assertGreater(first["electronicSteps"], 1)
        self.assertEqual(last["stage"], "full-verification")
        for key in ("electronicGradient", "nuclearResidual", "deltaDensity", "epcPotentialResidual"):
            self.assertLess(last[key], 1e-8)

    def test_hydrogen_and_deuterium_functionals(self):
        spec = case("D2O", "cc-pvdz")
        with self.assertRaisesRegex(ValueError, "mass-epc"):
            calculate(dict(spec, neoDftSolver="semi", epc="epc17-2"), advanced=True)
        result = calculate(dict(spec, neoDftSolver="semi"), advanced=True)
        self.assertEqual(result["neoDftSolver"], "semi-verified")
        self.assertAlmostEqual(result["energyHa"], -76.30845109092807, delta=2e-10)
        self.assertEqual(len(result["epcMassScales"]), 2)

    def test_response_from_verified_ground_state(self):
        result = calculate(dict(case("H2O", "6-31g", "NEO-TDDFT"),
                                neoDftSolver="semi"), advanced=True)
        self.assertEqual(result["neoDftSolver"], "semi-verified")
        self.assertAlmostEqual(result["energyHa"], -76.27846585662718, delta=2e-10)
        for row, expected in zip(result["states"], (.576323078, .581938094, .601471194), strict=True):
            self.assertAlmostEqual(row["excitationEV"], expected, delta=1e-6)

    def test_bad_predictor_cannot_publish_energy(self):
        original = runpy.run_path

        def inject(path, *args, **kwargs):
            module = original(path, *args, **kwargs)
            if Path(path).name == "neo_dft_fast.py":
                predict = module["predict"]

                def bad_energy(*args, **kwargs):
                    de, dp, trace = predict(*args, **kwargs)
                    trace["energyHa"] += .001
                    return de, dp, trace
                module["predict"] = bad_energy
            return module

        with patch("runpy.run_path", side_effect=inject):
            result = calculate(dict(case("LiH", "6-31g"), neoDftSolver="semi"), advanced=True)
        self.assertEqual(result["neoDftSolver"], "standard-fallback")
        self.assertAlmostEqual(result["energyHa"], -8.03431057274951, delta=2e-10)

    def test_invalid_solver(self):
        with self.assertRaisesRegex(ValueError, "neoDftSolver"):
            calculate(dict(case(), neoDftSolver="joint"), advanced=True)
        with self.assertRaisesRegex(ValueError, "does not apply"):
            calculate(dict(case(), kind="NEO-HF", method="rhf", neoDftSolver="semi"), advanced=True)


def benchmark():
    import json
    from statistics import median
    from time import perf_counter, process_time

    for solver in ("standard", "semi"):
        calculate(dict(case("LiH", "6-31g"), neoDftSolver=solver), advanced=True)
    for name, basis in (("LiH", "6-31g"), ("H2O", "sto-3g"), ("H2O", "6-31g")):
        spec = case(name, basis)
        rows = []
        order = ["standard", "semi"]
        for repeat in range(3):
            for solver in order:
                t, cpu = perf_counter(), process_time()
                r = calculate(dict(spec, neoDftSolver=solver), advanced=True)
                rows.append(dict(solver=solver, seconds=perf_counter()-t, cpu=process_time()-cpu,
                                 energyHa=r["energyHa"], mode=r.get("neoDftSolver","standard"),
                                 residual=r["trace"][-1]["nuclearResidual"]))
            order.reverse()
            if abs(rows[-1]["energyHa"]-rows[-2]["energyHa"]) > 2e-10:
                raise RuntimeError("energy check failed")
            pair = {row["solver"]:row for row in rows[-2:]}
            if pair["semi"]["mode"] != "semi-verified":
                raise RuntimeError("predictor declined")
            if repeat == 0 and pair["semi"]["seconds"] > pair["standard"]["seconds"]:
                break
        times = {key:median(row["seconds"] for row in rows if row["solver"]==key) for key in order}
        print(json.dumps(dict(system=name,basis=basis,trials=rows,median=times,
                              speedup=times["standard"]/times["semi"])), flush=True)


if __name__ == "__main__":
    if "--benchmark" in sys.argv:
        benchmark()
    else:
        unittest.main()
