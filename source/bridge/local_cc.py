"""Independent short-lived Psi4 worker. A single validated JSON job on stdin."""
import json
import math
import os
import sys
import tempfile
from contextlib import contextmanager

ELEMENTS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()
LOCAL = {"dlpno-ccsd", "dlpno-ccsd(t0)", "dlpno-ccsd(t)"}
BASIS = {"cc-pvdz", "cc-pvtz", "def2-svp", "def2-tzvp"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def validate(spec):
    require(isinstance(spec, dict) and spec.get("engine", "psi4") == "psi4", "Expected a Psi4 job")
    method = spec.get("method")
    require(method in {*LOCAL, "rhf", "pbe0", "b3lyp"}, "Unsupported Psi4 method")
    require(spec.get("basis") in BASIS and spec.get("task") == "sp", "Unsupported basis or task")
    require(spec.get("recovered", False) is False, "No automatic method switching for Psi4")
    require(not any(k in spec for k in ("advanced", "pyscf")), "Unexpected settings for Psi4")
    cores, memory = spec.get("cores"), spec.get("memoryMB")
    require(type(cores) is int and 1 <= cores <= 1024 and type(memory) is int
            and 256*cores <= memory <= 16777216, "Invalid cores or memory")
    o = spec.get("psi4", {})
    require(isinstance(o, dict) and o.keys() <= {"pno", "freezeCore", "cosx"}, "Unknown Psi4 option")
    o = {"pno": "normal", "freezeCore": method in LOCAL, "cosx": False, **o}
    require(o["pno"] in ("loose", "normal", "tight") and type(o["freezeCore"]) is bool
            and type(o["cosx"]) is bool, "Invalid PNO, frozen-core or COSX setting")
    require(method in LOCAL or not o["freezeCore"] and o["pno"] == "normal",
            "PNO and frozen-core options apply only to DLPNO calculations")
    require(type(spec.get("multiplicity")) is int and spec["multiplicity"] == 1,
            "Psi4 runner requires a closed-shell singlet")
    charge, atoms = spec.get("charge"), spec.get("atoms")
    require(type(charge) is int and abs(charge) <= 512 and isinstance(atoms, list)
            and 1 <= len(atoms) <= 256, "Invalid molecular charge or atom count")
    electrons, points = -charge, []
    for a in atoms:
        require(isinstance(a, dict) and set(a) == {"el", "x", "y", "z"} and a["el"] in ELEMENTS,
                "Expected H–Ar atoms with Cartesian coordinates")
        point = tuple(a[k] for k in "xyz")
        require(all(type(v) in (float, int) and -1e4 <= v <= 1e4 for v in point)
                and all(math.dist(point, prev) >= .1 for prev in points), "Invalid molecular geometry")
        points.append(point)
        electrons += ELEMENTS.index(a["el"]) + 1
    require(electrons > 0 and electrons % 2 == 0, "Inconsistent electron number for singlet")
    if method in LOCAL:
        require(electrons >= 4, "Use a system with at least two occupied pairs for DLPNO")
    return o


@contextmanager
def scratch_dir():
    # Native Windows PSIO may reject a non-ASCII absolute filename. Keep the
    # unique job-local folder, using a short relative path for the native API.
    original = os.getcwd()
    previous = os.environ.get("PSI_SCRATCH")
    with tempfile.TemporaryDirectory(prefix="aether-psi4-") as scratch:
        try:
            os.chdir(scratch)
            os.environ["PSI_SCRATCH"] = "."
            yield "./"
        finally:
            os.chdir(original)
            if previous is None:
                os.environ.pop("PSI_SCRATCH", None)
            else:
                os.environ["PSI_SCRATCH"] = previous


def run(spec):
    o = validate(spec)
    method, basis, cores = spec["method"], spec["basis"], spec["cores"]
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[k] = str(cores)
    # The validated element symbols and finite numbers below are the only
    # user data entering the geometry grammar. Never accept native directives.
    xyz = ["%d 1" % spec["charge"]]
    for a in spec["atoms"]:
        xyz.append("{el} {x:.15g} {y:.15g} {z:.15g}".format(**a))
    xyz.extend(["units angstrom", "symmetry c1", "no_reorient", "no_com"])
    with scratch_dir() as scratch:
        import psi4

        psi4.core.IOManager.shared_object().set_default_path(scratch)
        psi4.set_num_threads(cores)
        psi4.set_memory(spec["memoryMB"]*1000000)
        mol = psi4.geometry("\n".join(xyz))
        algorithm = "DFDIRJ+COSX" if o["cosx"] else "DF"
        options = dict(basis=basis, reference="rhf" if method in LOCAL or method == "rhf" else "rks",
                       scf_type=algorithm, freeze_core=o["freezeCore"], scf__maxiter=150,
                       scf__e_convergence=1.e-9, scf__d_convergence=1.e-8)
        if method in LOCAL:
            options["pno_convergence"] = o["pno"]
        psi4.set_options(options)
        try:
            requested = "hf" if method == "rhf" else method
            energy, wfn = psi4.energy(requested, molecule=mol, return_wfn=True)
            energy = float(energy)
            reference = float(psi4.core.variable("SCF TOTAL ENERGY")) if method in LOCAL else energy
            frozen = int(wfn.frzcpi()[0]) if method in LOCAL else 0
            require(math.isfinite(energy) and math.isfinite(reference), "Nonfinite Psi4 energy")
            if method in LOCAL:
                require(frozen < wfn.nalpha(), "No active occupied orbitals remain")
                require(abs(energy-reference) > 1e-12, "Missing correlation contribution")
        finally:
            psi4.core.clean()
        label = f"Psi4 {psi4.__version__} · {method.upper()} / {basis}"
        if method in LOCAL:
            label += " · " + o["pno"].title() + "PNO"
        label += " · " + algorithm
        return dict(task="sp", method=label, atoms=spec["atoms"], energyUnit="Ha",
                    energy=energy, energies=[reference, energy] if method in LOCAL else [energy],
                    converged=True, scfEnergy=reference, correlationEnergy=energy-reference,
                    orbitals=[], charges=[], frozen=frozen, **o)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    if "--pipe" in sys.argv:
        import threading
        spec = json.loads(sys.stdin.buffer.readline())

        def watch_owner():
            os.read(sys.stdin.fileno(), 1)
            os._exit(130)

        threading.Thread(target=watch_owner, daemon=True).start()
    else:
        spec = json.load(sys.stdin.buffer)
    reply = run(spec)
    print("AETHER_RESULT " + json.dumps(reply, ensure_ascii=True, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
