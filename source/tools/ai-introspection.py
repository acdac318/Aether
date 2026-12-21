"""Extract public API metadata from the kit. Executed in isolated Python, without simulation dependencies."""
import ast
import hashlib
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
BRIDGE = ROOT / "bridge"


def parse(path):
    return ast.parse(path.read_text(encoding="utf-8-sig"))


def functions(tree):
    for f in tree.body:
        if isinstance(f, (ast.FunctionDef, ast.AsyncFunctionDef)) and not f.name.startswith("_"):
            yield f.name, {"signature": f.name + "(" + ast.unparse(f.args) + ")",
                           "description": ast.get_docstring(f)}


def describe(path):
    # Never import the actual solvers. Import names can include optional
    # branches; report what is visible in this file, not a dependency lock.
    tree = parse(path)
    imports = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imports.update(a.name.split(".")[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imports.add(node.module.split(".")[0])
    available = {"numpy", "scipy", "pyscf", "h5py", "mpi4py", "cupy", "gpu4pyscf",
                 "ase", "pyblock2", "block2", "torch", "spglib", "openmm", "qiskit"}
    return {"source": path.relative_to(ROOT).as_posix(),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "observedImports": sorted(imports & available)}


def catalog():
    mcp = runpy.run_path(str(BRIDGE / "study_mcp.py"))
    api = mcp["api"]
    # Read the actual discovery handler. Do not query local package registries,
    # machine capacity, or system software; these are private and host-specific.
    api["versions"] = lambda: {}
    api["_operator"] = lambda **_: ()
    api["_capacity"] = lambda _: {}
    caps = mcp["call"]("aether_capabilities", {}, SimpleNamespace(timeout=None))
    routes = api["module"]("materials_study")["ROUTES"]
    if sorted(routes) != sorted(caps["materials"]):
        raise RuntimeError("Research dispatch and MCP capabilities disagree")
    module_for = {"orca":"local_engines.py", "psi4":"local_engines.py", "isolatedSkill":"isolated_skills.py", "pyscf": "jobs.py", "predictiveSCF": "predictive_scf.py", "bands": "bands.py",
                  "selectedCI": "selected_ci.py", "activeSpace": "active_design.py",
                  "PCET": "isotope_pcet.py", "ISOTOPE": "isotope_pcet.py",
                  "sqd": "study_quantum.py", "vqe": "study_quantum.py"}
    for name in caps["molecular"]:
        if name.startswith("NEO-") or name in ("TDA", "DeltaSCF", "IR", "NMR"):
            module_for[name] = "theory.py"
    implementations = {**routes, **module_for}
    sources = {file: describe(BRIDGE / file) for file in sorted(set(implementations.values()))}
    neo = runpy.run_path(str(BRIDGE / "theory.py"))["NEO_LIMITS"]
    if set(neo) != {k for k in caps["molecular"] if k.startswith("NEO-")}:
        raise RuntimeError("Study and molecular NEO methods disagree")
    solver = describe(BRIDGE / "multicomponent.py")
    studies = parse(BRIDGE / "study_api.py")
    sdk = parse(BRIDGE / "__init__.py")
    classes = {c.name: dict(functions(c)) for c in studies.body if isinstance(c, ast.ClassDef)
               and not c.name.startswith("_")}
    return {
        "skills": api["Study"].skills(limit=200),
        "tools": [mcp["schema"](name) for name in mcp["tools"]],
        "kinds": {key: caps[key] for key in ("materials", "molecular", "other")},
        "cpuScheduleKinds": list(api["_CPU_JOBS"]),
        "implementations": {name: {**sources[file], **({"limits": neo[name], "solver": solver} if name in neo else {})}
                            for name, file in sorted(implementations.items())},
        "python": {"functions": dict(functions(sdk)), "studyFunctions": dict(functions(studies)),
                   "classes": classes},
    }


if __name__ == "__main__":
    print(json.dumps(catalog(), allow_nan=False, sort_keys=True))
