"""Aether local ASE bridge. Only explicitly approved local code and weights are loaded."""
import argparse
import contextlib
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import types

ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
            "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
            "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf "
            "Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
DEFAULTS = dict(format="aether.model-job.v1", charge=0, multiplicity=1, cell=None, pbc=[False]*3, task="sp",
                device="cpu", steps=50, fmax=.05, label="", source="", parameters={})
RESERVED = {"constructor", "toString", "isPrototypeOf", "propertyIsEnumerable", "valueOf",
            "toLocaleString", "hasOwnProperty"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def finite(x, limit=1e6):
    return type(x) in (float, int) and -limit <= x <= limit


def vector(v, limit=1e6):
    return isinstance(v, list) and len(v) == 3 and all(finite(x, limit) for x in v)


# Set by the host after it verifies the registry. Never take resource limits from a job.
_WORKER = json.loads(os.environ.get("AETHER_WORKER_POLICY", "{}"))


def validate(spec):
    check(isinstance(spec, dict) and spec.keys() <= DEFAULTS.keys() | {"atoms", "model"}, "Unknown job setting")
    p = copy.deepcopy({**DEFAULTS, **spec})
    check(p["format"] == DEFAULTS["format"] and p.get("model") in ("orb-v4", "orbmol-v4", "orb-v3", "custom", "lj"),
          "Unknown model or job format")
    check(p["task"] in ("sp", "opt") and p["device"] in ("cpu", "cuda"), "Invalid task or device")
    params = p["parameters"]
    check(isinstance(params, dict) and len(params) <= (_WORKER.get('maxParameters', 32) if p['model'] == 'custom' else 32) and
          (not params or p["model"] in ("custom", "orb-v4", "orbmol-v4")), "Invalid calculator parameters")
    for key, value in params.items():
        check(isinstance(key, str) and key not in RESERVED and re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,31}", key)
              and (type(value) is bool or type(value) in (float, int) and -sys.float_info.max <= value <= sys.float_info.max
                   or isinstance(value, str) and len(value) <= 256 and (not value or value.isprintable())),
              "Expected named, finite scalar parameters")
    for k, lo, hi in (("charge", -512, 512), ("multiplicity", 1, 512), ("steps", 1, 2000)):
        check(type(p[k]) is int and lo <= p[k] <= hi, "Invalid " + k)
    check(finite(p["fmax"], 100) and p["fmax"] > 0, "Use a positive fmax in eV/angstrom")
    check(all(isinstance(p[k], str) and len(p[k]) <= 2048 and (not p[k] or p[k].isprintable())
              for k in ("source", "label")), "Invalid source/label metadata")
    check(isinstance(p["pbc"], list) and len(p["pbc"]) == 3 and all(type(b) is bool for b in p["pbc"]),
          "PBC requires three booleans")
    cell = p["cell"]
    if cell is not None:
        check(isinstance(cell, list) and len(cell) == 3 and all(vector(v) for v in cell), "Expected a 3x3 cell in angstrom")
        (a,b,c),(d,e,f),(g,h,i) = cell
        check(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g) > 1e-8, "Use a right-handed cell of positive volume")
    check(not any(p["pbc"]) or cell is not None, "PBC needs a cell")
    if p["model"] in ("orb-v3", "lj"):
        check(p["charge"] == 0 and p["multiplicity"] == 1, "This model has no charge or spin inputs. Use neutral settings")
    if p["model"] == "orb-v3":
        check(all(p["pbc"]) or not any(p["pbc"]), "Orb-v3 adapter supports fully periodic or isolated systems")
    if p["model"] == "lj":
        check(p["device"] == "cpu", "The Lennard-Jones test runs on CPU")
        if any(p["pbc"]):
            check(all(cell[k][k] >= 6 for k in range(3) if p["pbc"][k])
                  and all(cell[k][l] == 0 for k in range(3) for l in range(3) if k != l),
                  "Periodic LJ requires an axis-aligned box with each periodic length at least 6 Å")
    atoms = p.get("atoms")
    check(isinstance(atoms, list) and 1 <= len(atoms) <= (512 if p["model"] == "lj" else _WORKER.get('maxAtoms', 10000)), "Invalid atom count")
    for atom in atoms:
        check(isinstance(atom, dict) and set(atom) == {"el", "x", "y", "z"} and atom["el"] in ELEMENTS and
              vector([atom[k] for k in "xyz"]), "Use elements and finite x,y,z in Å")
    return p


def local_file(filename, pin, source=False):
    check(filename and isinstance(pin, str) and re.fullmatch("[0-9a-f]{64}", pin),
          "Supply an absolute local file and its lowercase SHA-256")
    path = Path(filename)
    check(path.is_absolute() and not (os.name == "nt" and str(path).startswith("\\\\"))
          and not path.is_symlink() and path.is_file(), "Expected a local regular file")
    check(0 < path.stat().st_size <= (1024*_WORKER.get('adapterKiB', 1024) if source else 8*1024**3), "Invalid file size")
    if source:
        check(path.suffix.lower() == ".py", "Expected a Python calculator factory")
        data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
    else:
        hasher = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1048576), b""):
                hasher.update(block)
        actual = hasher.hexdigest()
    check(actual == pin, "SHA-256 mismatch")
    return data if source else path


def calculator(p, plugin, weights, sha256, trust_code, trust_weights):
    if p["model"] == "lj":
        check(not any((plugin, weights, sha256, trust_code, trust_weights)), "LJ accepts no external files")
        return None, "Lennard-Jones test · ε 0.01 eV, σ 1 Å, shifted cutoff 3 Å"
    if p["model"] == "orb-v3":
        check(trust_weights is True and not (plugin or trust_code), "Orb-v3 requires --weights, --sha256 and --trust-weights")
        path = local_file(weights, sha256)
        from orb_models.forcefield import pretrained
        from orb_models.forcefield.inference.calculator import ORBCalculator
        # Always pass the verified local path. Never use the default remote URL.
        network, adapter = pretrained.orb_v3_conservative_inf_omat(
            weights_path=str(path), device=p["device"], precision="float32-high")
        return ORBCalculator(network, atoms_adapter=adapter, device=p["device"]), "Orb-v3 conservative inf OMAT"
    check(trust_code is True and not (weights or trust_weights),
          p["model"]+" needs your authorized local ASE adapter with --plugin, --sha256 and --trust-code. No fallback.")
    source = local_file(plugin, sha256, True)
    module = types.ModuleType("aether_model_plugin")
    module.__file__ = str(plugin)
    exec(compile(source, str(plugin), "exec"), module.__dict__)
    check(callable(getattr(module, "create_calculator", None)), "Define create_calculator(job)")
    # Provenance fields are display-only. Do not pass links to the loader.
    calc = module.create_calculator(copy.deepcopy({k:v for k,v in p.items() if k not in ("source", "label")}))
    check(callable(getattr(calc, "get_forces", None)) and callable(getattr(calc, "get_potential_energy", None)),
          "Factory must return an ASE calculator providing forces and energy")
    return calc, "User-supplied ASE calculator · "+type(calc).__name__


def lennard_jones(p, xyz):
    """Simple test potential, equal parameters for every element."""
    energy = 0.
    forces = [[0., 0., 0.] for _ in xyz]
    for i, ri in enumerate(xyz):
        for j in range(i):
            d = [ri[k]-xyz[j][k] for k in range(3)]
            for k in range(3):
                if p["pbc"][k]:
                    size = p["cell"][k][k]
                    d[k] -= size*round(d[k]/size)
            r2 = sum(v*v for v in d)
            check(r2 > 1e-8, "Coincident atoms, including periodic images")
            if r2 >= 9:
                continue
            q = r2**-3
            energy += .04*(q*q-q-3.**-12+3.**-6)
            scale = .24*(2*q*q-q)/r2
            for k in range(3):
                forces[i][k] += scale*d[k]
                forces[j][k] -= scale*d[k]
    return energy, forces


def compute(spec, *, plugin=None, weights=None, sha256=None, trust_code=False, trust_weights=False):
    p = validate(spec)
    calc, implementation = calculator(p, plugin, weights, sha256, trust_code, trust_weights)
    xyz = [[a[k] for k in "xyz"] for a in p["atoms"]]
    versions = {}
    if calc is not None:
        import ase
        versions["ase"] = ase.__version__
        atoms = ase.Atoms(symbols=[a["el"] for a in p["atoms"]], positions=xyz, cell=p["cell"], pbc=p["pbc"],
                          info={"charge":p["charge"], "multiplicity":p["multiplicity"]})
        atoms.calc = calc

    def evaluate(x):
        if calc is None:
            e, forces = lennard_jones(p, x)
        else:
            atoms.set_positions(x)
            e = float(atoms.get_potential_energy())
            raw = atoms.get_forces()
            forces = raw.tolist() if hasattr(raw, "tolist") else raw
        check(finite(e, 1e100) and isinstance(forces, list) and len(forces) == len(x)
              and all(vector(v, 1e100) for v in forces), "Expected finite eV and an N×3 eV/Å array")
        return e, forces, max(math.hypot(*v) for v in forces)

    e, forces, peak = evaluate(xyz)
    evaluations, trajectory = 1, []
    status = "single-point"
    if p["task"] == "opt":
        status = "step-limit"
        movement = .08
        for step in range(p["steps"]+1):
            trajectory.append(dict(step=step, energyEV=e, maxForce=peak))
            if peak <= p["fmax"]:
                status = "force-converged"
                break
            if step == p["steps"]:
                break
            # Fixed-cell steepest descent with energy-decreasing backtracking.
            for _ in range(20):
                trial = [[v+movement*f/peak for v, f in zip(row, force)] for row, force in zip(xyz, forces)]
                ee, ff, mm = evaluate(trial)
                evaluations += 1
                if ee < e:
                    xyz, e, forces, peak = trial, ee, ff, mm
                    movement = min(movement*1.4, .12)
                    break
                movement *= .5
            else:
                status = "line-search-stalled"
                break
    final = [dict(el=a["el"], x=r[0], y=r[1], z=r[2]) for a, r in zip(p["atoms"], xyz)]
    return {**p, "format":"aether.model-result.v1", "atoms":final, "energyEV":e, "forces":forces,
            "forceUnit":"eV/Å", "maxForce":peak, "status":status, "converged":status in ("single-point","force-converged"),
            "stepsTaken":max(0,len(trajectory)-1), "evaluations":evaluations, "trajectory":trajectory,
            "sha256":sha256, "implementation":implementation, "versions":versions}


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("input", type=Path, nargs="?", help="Job JSON, defaults to standard input")
    arg.add_argument("--plugin", type=Path)
    arg.add_argument("--weights", type=Path)
    arg.add_argument("--sha256")
    arg.add_argument("--trust-code", action="store_true", help="Execute this reviewed local Python code with my privileges")
    arg.add_argument("--trust-weights", action="store_true", help="Use this reviewed local Orb-v3 OMAT checkpoint")
    args = vars(arg.parse_args())
    path = args.pop("input")
    input_limit = _WORKER.get('inputMiB', 8)*1024**2
    if path is not None:
        check(path.is_file() and path.stat().st_size <= input_limit, "File exceeds input limit")
        data = path.read_bytes()
    else:
        data = sys.stdin.buffer.read(input_limit + 1)
    check(len(data) <= input_limit, "Input exceeds configured limit")
    with contextlib.redirect_stdout(sys.stderr):
        result = compute(json.loads(data.decode("utf-8-sig")), **args)
    print(json.dumps(result, allow_nan=False, ensure_ascii=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except Exception as err:
        print(f"{type(err).__name__}: {err}", file=sys.stderr)
        raise SystemExit(1)
