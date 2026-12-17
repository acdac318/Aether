"""Strict QCSchema v1 energy adapter for Aether's local PySCF solver."""
from copy import deepcopy
import re

from . import jobs

__all__ = ["from_atomic_input", "to_atomic_result", "run_atomic_input"]

_METHODS = {"hf", "rhf", "uhf", "rohf", "pbe", "pbe0", "b3lyp", "mp2", "ccsd", "ccsd(t)"}


def _require(test, message):
    if not test:
        raise ValueError(message)


def _fields(value, keys, label):
    _require(isinstance(value, dict), f"{label} must be an object")
    other = value.keys() - set(keys.split())
    if other:
        raise ValueError(f"Unsupported {label} fields: " + ", ".join(map(str, other)))


def _number(x):
    return type(x) in (int, float) and -1e100 < x < 1e100


def _string(x, limit=128):
    return (isinstance(x, str) and 0 < len(x) <= limit and x.strip()
            and not re.search(r"[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]", x))


def _version(value, name, number):
    n = value.get("schema_version", number)
    _require(value.get("schema_name", name) == name and type(n) is int and n == number,
             f"Expected {name} v{number}")
    if "provenance" in value:
        provenance = value["provenance"]
        _fields(provenance, "creator version routine", "provenance")
        _require("creator" in provenance and all(_string(x, 256) for x in provenance.values()),
                 "Unsupported provenance")
    _require(value.get("extras", {}) == {}, "Nonempty extras are unsupported")


def _bohr():
    # Use the same unit factor that the installed gto.M uses to undo our
    # conversion. The QCSchema geometry itself always stays in bohr.
    from pyscf.lib import param
    return float(param.BOHR)


def from_atomic_input(data, *, cores=1, memory_mb=1024):
    """Validate a JSON AtomicInput and return a compute()-ready Aether job."""
    _fields(data, "id schema_name schema_version molecule driver model keywords protocols extras provenance",
            "AtomicInput")
    _version(data, "qcschema_input", 1)
    _require(data.get("id") is None or _string(data["id"]), "Unsupported id")
    _require(data.get("driver") == "energy", "Only driver=energy is supported")
    _require(data.get("protocols", {}) == {}, "Only empty protocols are supported")
    model = data.get("model")
    _fields(model, "method basis", "model")
    _require(_string(model.get("method")) and _string(model.get("basis")), "Use named method and basis")
    method, basis = model["method"].lower(), model["basis"].lower()
    _require(method in _METHODS and basis in jobs.BASIS - {"crenbl"}, "Unsupported method or basis")
    m = data.get("molecule")
    _fields(m, "schema_name schema_version symbols geometry name molecular_charge molecular_multiplicity "
               "validated fix_com fix_orientation real provenance extras", "molecule")
    _version(m, "qcschema_molecule", 2)
    for flag in ("validated", "fix_com", "fix_orientation"):
        _require(type(m.get(flag, False)) is bool, f"Invalid {flag}")
    symbols, geometry = m.get("symbols"), m.get("geometry")
    _require(isinstance(symbols, list) and 1 <= len(symbols) <= 512
             and all(el in jobs.ALL_ELEMENTS[:18] for el in symbols), "Expected H–Ar symbols")
    n = len(symbols)
    real = m.get("real", [True]*n)
    _require(isinstance(real, list) and len(real) == n and all(x is True for x in real), "Ghost atoms unsupported")
    _require(isinstance(geometry, list) and len(geometry) == 3*n and all(_number(x) for x in geometry),
             "Expected a flat 3N array in bohr")
    q, mult = m.get("molecular_charge", 0), m.get("molecular_multiplicity", 1)
    _require(_number(q) and int(q) == q and type(mult) is int, "Use integer charge and multiplicity")
    name = m.get("name", "Molecule")
    _require(_string(name, 64), "Invalid molecular name")
    if method == "hf":
        method = "rhf" if mult == 1 else "uhf"
    kw = data.get("keywords", {})
    _fields(kw, "conv_tol max_cycle grid_level", "keywords")
    _require("grid_level" not in kw or method in jobs.DFT, "grid_level requires a DFT method")
    names = {"conv_tol": "convTol", "max_cycle": "maxCycle", "grid_level": "grid"}
    opts = {names[k]: v for k, v in kw.items()}
    factor = _bohr()
    atoms = [dict(el=el, x=geometry[i]*factor, y=geometry[i+1]*factor, z=geometry[i+2]*factor)
             for i, el in zip(range(0, 3*n, 3), symbols)]
    spec = dict(name=name, engine="pyscf", format="aether.pyscf.v1", method=method, basis=basis, task="sp",
                atoms=atoms, charge=int(q), multiplicity=mult, cores=cores, memoryMB=memory_mb, pyscf=opts)
    spec["pyscf"] = deepcopy(jobs.validate(spec))
    return spec


def to_atomic_result(data, result):
    """Export a matching converged Aether single point as an AtomicResult."""
    from . import __version__
    _require(isinstance(result, dict) and result.get("format") == "aether.external.v1"
             and result.get("task") == "sp" and result.get("energyUnit") == "Ha"
             and result.get("converged") is True and _number(result.get("energy")),
             "Expected a converged Aether energy in Ha")
    record = result.get("calculation")
    _require(isinstance(record, dict), "Missing PySCF calculation record")
    spec = from_atomic_input(data, cores=record.get("cores"), memory_mb=record.get("memoryMB"))
    _require(record == spec and all(type(result.get(k)) is int and result[k] == spec[k]
                                    for k in ("charge", "multiplicity")),
             "Calculation does not match this AtomicInput")
    actual = result.get("atoms")
    _require(isinstance(actual, list) and len(actual) == len(spec["atoms"]) and all(
        isinstance(a, dict) and a.get("el") == b["el"]
        and all(_number(a.get(k)) and abs(a[k]-b[k]) < 1e-9 for k in "xyz")
        for a, b in zip(actual, spec["atoms"])), "Result geometry changed")
    settings = result.get("electronicSettings")
    spin = spec["multiplicity"]-1
    method = spec["method"]
    ref = ("UKS" if spin else "RKS") if method in jobs.DFT else (
        method.upper() if method in ("rhf", "rohf", "uhf") else "UHF" if spin else "RHF")
    ne = sum(jobs.ALL_ELEMENTS.index(a["el"])+1 for a in actual)-spec["charge"]
    alpha, beta = (ne+spin)//2, (ne-spin)//2
    _require(isinstance(settings, dict) and _string(settings.get("pyscfVersion"))
             and settings.get("basis") == spec["basis"] and settings.get("reference") == ref
             and settings.get("xc") == jobs.DFT.get(method)
             and settings.get("integrals") == "conventional" and settings.get("hamiltonian") == "nonrelativistic"
             and settings.get("alpha") == alpha and settings.get("beta") == beta
             and result.get("ecp") == "none" and result.get("ecpElectrons") == 0
             and isinstance(result.get("basisDigest"), str) and re.fullmatch("[0-9a-f]{64}", result["basisDigest"]),
             "Missing or inconsistent electronic provenance")
    energy, scf, corr = result["energy"], result.get("scfEnergy"), result.get("correlationEnergy")
    _require(_number(scf) and _number(corr) and abs(energy-scf-corr) < 1e-9
             and (method in jobs.POST or abs(corr) < 1e-9), "Energy components do not agree")
    props = dict(return_energy=energy, scf_total_energy=scf, calcinfo_natom=len(actual),
                 calcinfo_nalpha=alpha, calcinfo_nbeta=beta)
    if method in jobs.POST:
        prefix = "ccsd_prt_pr" if method == "ccsd(t)" else method
        props[prefix+"_total_energy"] = energy
        props[prefix+"_correlation_energy"] = corr
    molecule = deepcopy(data["molecule"])
    molecule.update(schema_name="qcschema_molecule", schema_version=2,
                    molecular_charge=spec["charge"], molecular_multiplicity=spec["multiplicity"])
    # Do not forward the caller's instruction to skip downstream validation.
    molecule.pop("validated", None)
    extra = dict(version=__version__, basis_digest=result["basisDigest"], reference=ref,
                 method=method, bohr_to_angstrom=_bohr(), cores=spec["cores"], memory_mb=spec["memoryMB"])
    out = dict(schema_name="qcschema_output", schema_version=1, success=True, driver="energy",
               molecule=molecule, model=deepcopy(data["model"]), keywords=deepcopy(data.get("keywords", {})),
               properties=props, return_result=energy, extras={"aether": extra},
               provenance=dict(creator="PySCF", version=settings["pyscfVersion"], routine="aether_research.compute"))
    if data.get("id") is not None:
        out["id"] = data["id"]
    return out


def run_atomic_input(data, *, cores=1, memory_mb=1024):
    """Run a validated energy calculation locally. Errors raise, never yield success."""
    from . import compute
    spec = from_atomic_input(data, cores=cores, memory_mb=memory_mb)
    return to_atomic_result(data, compute(spec))
