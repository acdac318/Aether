"""Compute typed Aether job records locally."""
from collections.abc import Mapping
from copy import deepcopy
import json
import math
import os
import re

from . import basis, jobs
from .study_api import Study, crystal, studies, AETHER_VERSION as __version__
from .qcschema import from_atomic_input, to_atomic_result, run_atomic_input
from .project import Project, ProjectError, Workflow, Job, Molecule, Results, resources, methods


def gfn2_xtb(atoms, **options):
    """Isolated-molecule native xTB gradients, displacements or a partial Cartesian Hessian."""
    return crystal_study(dict(kind="gfn2Xtb", atoms=atoms, **options))


def dmrg(spec):
    """Run the local finite DMRG solver. See docs/dmrg.md for model limits."""
    job=dict(spec)
    if job.setdefault("kind","dmrg") != "dmrg":
        raise ValueError("Expected kind dmrg")
    return crystal_study(job)


def atom_pimd(spec):
    """Sample an atomic ring polymer in a finite or orthorhombic cell."""
    job = dict(spec)
    if job.setdefault("kind", "atomPimd") != "atomPimd":
        raise ValueError("Expected kind atomPimd")
    return crystal_study(job)


def hubbard_study(spec):
    """Solve a half-filled, repulsive 1D Hubbard ring in its ground state."""
    job = dict(spec)
    if job.setdefault("kind", "hubbardRing") != "hubbardRing":
        raise ValueError("Expected kind hubbardRing")
    return crystal_study(job)


def target_grid(spec):
    """Choose evaluations for a molecular minimum or an indirect mesh gap."""
    job=dict(spec)
    if job.setdefault("kind","targetGrid") != "targetGrid":
        raise ValueError("Expected kind targetGrid")
    return crystal_study(job)


def crystal_study(spec):
    """Run a materials study from a local JSON-compatible input."""
    from .materials_study import calculate
    return calculate(deepcopy(dict(spec)))


def band_gap(spec):
    """Run a local periodic Kohn-Sham calculation with a reviewed cell and k mesh."""
    from .bands import calculate
    return calculate(deepcopy(dict(spec)))


def neo_energy(atoms, sites, **options):
    """A fixed-geometry NEO-HF energy and verification diagnostics for H or D."""
    from .isotope_pcet import neo_energy as solve
    return solve(atoms, sites, **options)


def neo_scan(geometries, sites, **options):
    """Run ordered fixed-geometry H/D NEO-HF pairs with per-worker memory limits."""
    from .isotope_pcet import neo_scan as scan
    return scan(geometries, sites, **options)


def isotope_study(spec):
    """Calculate a paired H/D study or a parameterized nonadiabatic PCET model."""
    from .isotope_pcet import calculate
    return calculate(deepcopy(dict(spec)))


def isotope_density(spec, *, anchor, levels=(), target_a=1.e-4, field='bondSigmaA'):
    """Compare H/D density moments and optional one-axis basis refinements."""
    from .isotope_audit import scan
    return scan(deepcopy(dict(spec)),anchor=anchor,levels=levels,target_a=target_a,field=field)


def quantum_study(spec):
    """Run a validated local NEO, singlet TDA or MOM-DeltaSCF study."""
    from .theory import calculate
    return calculate(deepcopy(dict(spec)), advanced=True)


def spectrum(spec):
    """Run a local harmonic IR or RHF/GIAO NMR calculation."""
    from .theory import calculate
    return calculate(deepcopy(dict(spec)))


__all__ = ["gfn2_xtb", "Study", "crystal", "studies", "dmrg", "hubbard_study", "target_grid", "crystal_study", "band_gap", "neo_scan", "isotope_study", "isotope_density", "quantum_study", "spectrum", "from_atomic_input", "to_atomic_result", "run_atomic_input", "basis", "compute", "compute_psi4", "__version__", "Project", "ProjectError", "Workflow",
           "Job", "Molecule", "Results", "resources", "methods", "neo_energy"]


def _request(spec, kwargs, engine, defaults):
    if spec is not None and not isinstance(spec, Mapping):
        raise TypeError("Pass a job mapping or keyword arguments")
    if spec is not None and kwargs:
        raise TypeError("Pass one job mapping or keyword arguments, not both")
    supplied = deepcopy(dict(spec) if spec is not None else kwargs)
    template = dict(name="Molecule", task="sp", charge=0, multiplicity=1, cores=1,
                    memoryMB=1024, engine=engine, format=f"aether.{engine}.v1", **defaults)
    if supplied.keys() - template.keys() - {"atoms"}:
        raise ValueError("Unsupported keys in job input")
    record = {**template, **supplied}
    if record["format"] != template["format"] or record["engine"] != engine:
        raise ValueError("Wrong engine or job format")
    if (not isinstance(record["name"], str) or not record["name"].strip() or
            len(record["name"]) > 64 or re.search(r"[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]", record["name"])):
        raise ValueError("Choose a plain molecule name of 1–64 characters")
    if (not isinstance(record.get("atoms"), list) or not all(isinstance(a, dict) and
            set(a) == {"el", "x", "y", "z"} for a in record["atoms"])):
        raise ValueError("Supply a list of {el, x, y, z} atom mappings in angstrom")
    if engine == "pyscf" and isinstance(record.get("basis"),dict):
        settings = dict(record.get("pyscf", {}))
        if "basisMap" in settings or "default" not in record["basis"]:
            raise ValueError("Use one assignment map with a default basis")
        mapping = {}
        for key, name in record["basis"].items():
            if key == "default":
                continue
            index = key.removeprefix("atom:")
            if index in mapping or key.startswith("atom:") and not re.fullmatch(r"[1-9][0-9]*",index):
                raise ValueError("Invalid or duplicate atom basis")
            mapping[index] = name.lower()
        record["basis"] = record["basis"]["default"].lower()
        record["pyscf"] = dict(settings, basisMap=mapping)
    return record


def _result(record, reply):
    result = dict(reply, format="aether.external.v1", name=record["name"],
                  charge=record["charge"], multiplicity=record["multiplicity"])
    result["calculation" if record["engine"] == "pyscf" else "psi4Calculation"] = record
    if "dipole" in result:
        result["dipoleDebye"] = math.hypot(*result["dipole"])
    json.dumps(result, allow_nan=False)
    return result


def compute(spec=None, *, verbose=False, **kwargs):
    """Run one PySCF job. Return an Aether external result as a Python dict."""
    record = _request(spec, kwargs, "pyscf", dict(method="rhf", basis="sto-3g", pyscf={}))
    record["pyscf"] = jobs.validate(record)
    keys = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
    previous = {k: os.environ.get(k) for k in keys}
    try:
        for key in keys:
            os.environ[key] = str(record["cores"])
        from pyscf import lib
        with lib.with_omp_threads(record["cores"]):
            reply = jobs.run(record, verbose=4 if verbose else 0)
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    return _result(record, reply)


def compute_psi4(spec=None, *, verbose=False, **kwargs):
    """Run Psi4 in a fresh child process in this environment, with no shell."""
    from pathlib import Path
    import subprocess
    import sys
    import tempfile
    from . import local_cc

    record = _request(spec, kwargs, "psi4", dict(method="dlpno-ccsd", basis="cc-pvdz", psi4={}))
    record["psi4"] = local_cc.validate(record)
    env = os.environ.copy()
    prefix = Path(sys.executable).parent
    if os.name == "nt" and (prefix / "Library" / "bin").is_dir():
        env["PATH"] = os.pathsep.join(map(str, (prefix, prefix/"Library"/"bin",
                                             prefix/"Scripts", env.get("PATH", ""))))
    with tempfile.TemporaryDirectory(prefix="aether-psi4-job-") as tmp:
        env.update(TMPDIR=tmp, TMP=tmp, TEMP=tmp)
        p = subprocess.run([sys.executable, "-I", "-B", str(Path(local_cc.__file__).resolve())],
                           input=json.dumps(record), text=True, encoding="utf-8", errors="replace",
                           cwd=tmp, env=env, shell=False, capture_output=True)
    if verbose:
        print(p.stdout, p.stderr)
    lines = [line for line in p.stdout.splitlines() if line.startswith("AETHER_RESULT ")]
    if p.returncode or len(lines) != 1:
        raise RuntimeError("Psi4 computation failed. Check this Python environment and settings. "
                           + (p.stderr[-1200:] or p.stdout[-1200:]))
    return _result(record, json.loads(lines[0][14:]))
