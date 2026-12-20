# Aether Research

Aether Research provides a Python API for periodic nuclear–electronic orbital (NEO) calculations of H/D isotope effects in crystals on workstation CPUs. It also runs molecular electronic structure calculations with [PySCF](https://pyscf.org/). Aether job and result records use JSON-compatible data. Use Python 3.10 or later. In a source checkout, run the following command from the directory containing pyproject.toml.

```sh
python -m pip install .
python -c "import aether_research as ae; print(ae.__version__)"
```

If you have a wheel, replace the dot with its exact local path. An index connection may be needed for missing Python dependencies. No Aether account, browser or ORCA installation is required. For local use, choose a Python environment supported by PySCF. Use an existing Linux environment under WSL if needed.

### Use the local Job Center

For a shared GUI and Python project, first start the Job Center with the PySCF engine enabled. Use a local Python process on the same host. Keep the private startup URL out of notebooks, chat and logs. Provide it at a hidden prompt or set the private `AETHER_SESSION` environment variable before connecting.

```python
from getpass import getpass
import aether_research as ae

p = ae.Project.create("Hydrogen", session=getpass("Private session or startup URL "))
print(p.methods.available())
mol = p.molecule.from_xyz("H 0 0 0\nH 0 0 0.74")
print(mol.preflight())
job = mol.energy().wait(timeout=90)
print(job.validate())
p.export("hydrogen.zip")
```

`Project.create` records a goal in the server's current directory. Set `AETHER_PROJECT` to a separate private folder before launching the controller for a persistent project. The SDK never starts a server, installs engines or retries a submission implicitly. A wait timeout leaves jobs running. Check `p.jobs()` before resubmission. `job.validate()` reports available checks and flags missing evidence. See the Kit's `docs/project-python.md` for budgets, dependent workflows and local rendering.

### Run a local calculation directly

```python
import json
from aether_research import compute

job = {
    "name": "Hydrogen",
    "atoms": [{"el": "H", "x": 0, "y": 0, "z": z} for z in (0, 0.74)],
    "method": "rhf", "basis": "sto-3g", "task": "sp",
    "charge": 0, "multiplicity": 1, "cores": 1, "memoryMB": 512,
}
result = compute(job)
print(result["energy"], result["energyUnit"])
print(json.dumps(result["electronicSettings"], indent=2))
```

The example should give about −1.1167593074 Ha. Coordinates use Å. The output includes the input calculation record, method settings, converged electronic energy, orbital occupations and Mulliken populations. It can be saved as JSON for Aether. `compute` accepts a mapping or keyword arguments and defaults to RHF/STO-3G, neutral singlet, one CPU thread and 1024 MB.

Use `method="pbe0"` and `task="optfreq"` for a geometry optimization and harmonic analysis. For elements beyond Ar choose a def2 basis. Rb–La and Hf–Rn require `pyscf={"ecp":"def2"}`. Ce–Lu are unsupported. For a vacuum single point on an all-electron system, `pyscf={"x2c":True}` requests scalar spin-free X2C. `pyscf={"sgx":True}` uses PySCF DF-J and SGX exchange for an RHF, UHF, PBE0 or B3LYP vacuum single point. This selection makes no equivalence claim to other programs' algorithms.

Check spin, basis and numerical settings for each problem. Large systems can need considerable memory and disk. Timings depend on hardware, integration grid, thresholds and molecular structure. Keep computational jobs in separate processes if running concurrently.

### Optional independent Psi4 backend

The wheel also exports `compute_psi4`. Install Psi4 separately in the active Python environment, for example through conda-forge. If using a dedicated Psi4 environment without PySCF, install the supplied wheel there with `python -m pip install --no-deps --no-index --find-links . aether-research` and use only `compute_psi4`. The two drivers run independently.

```python
from aether_research import compute_psi4

water = [dict(el="O", x=0, y=0, z=0),
         dict(el="H", x=0, y=-0.757, z=0.587),
         dict(el="H", x=0, y=0.757, z=0.587)]
r = compute_psi4(name="Water", atoms=water, method="dlpno-ccsd(t0)",
                 basis="cc-pvdz", psi4={"freezeCore": True, "pno": "normal"})
print(r["method"], r["energy"])
```

The independent Psi4 workflow runs a fresh subprocess with the current Python executable. It supports H–Ar closed-shell single points with RHF, B3LYP, PBE0, DLPNO-CCSD, semicanonical DLPNO-CCSD(T0) and iterative DLPNO-CCSD(T). The names of triples corrections can differ across programs. Choose the algorithm explicitly. See the [Psi4 DLPNO guide](https://psi4.github.io/psi4docs/master/dlpnocc.html).
