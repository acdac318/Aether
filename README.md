# Aether 0.5.0

Aether is a computational chemistry engine for electronic structure and the quantum motion of nuclei. Run paired isotope calculations, inspect the individual band energies, and test how much the result changes when you refine the basis or the integration grid.

This repository contains the **research source edition**. It includes the Python engine, the local Study and MCP interfaces, the periodic MPI driver, and the molecular figure renderer. The desktop and web distributions, external libraries, research datasets, and article files are separate.

## Start with a calculation

Use Python 3.10 or later on a system supported by PySCF. From the source directory, create a virtual environment and install the package. This can download the build dependencies and the numerical libraries specified in [pyproject.toml](pyproject.toml).

~~~sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
~~~

The following example uses the small input in [examples/periodic-neo.json](examples/periodic-neo.json). Run it from the repository root after installation.

~~~python
import json
from pathlib import Path
import aether as ae

job = json.loads(Path("examples/periodic-neo.json").read_text(encoding="utf-8"))
result = ae.crystal_study(job)
for isotope in ["clamped", "H", "D"]:
    print(isotope, result[isotope]["gapEV"], "eV")
print("D minus H", result["deltaGapMeV"], "meV")
print("SCF convergence", result["converged"])
print("Physical convergence", result["physicalConvergence"])
~~~

The three states share one input structure. The initial calculation fixes the nuclei. The next two calculations allow the selected hydrogen or deuterium densities to relax with the electrons. The signed difference is meaningful only for the stated Hamiltonian, geometry, basis and sampling. The small example is a test of the installation. Check the grid, nuclear and electronic bases, cell, treatment of electronic correlation and definition of the band edge before interpreting a shift.

## Research workflows

| Goal | Entry point |
| --- | --- |
| Select quantum sites and understand the radial approximation | [Periodic NEO](docs/periodic-neo.md) |
| Generate a cubic ice cell and check the proton arrangement | [Ice structures](bridge/ice_rules.py) and [tests](tests/ice_rules_test.py) |
| Separate the mass and volume contributions to the direct gap at X | [Screened exchange in rock-salt LiH](docs/lih-screened.md) |
| Evaluate electronic structure and molecular properties | [Molecular jobs](bridge/jobs.py) |
| Study proton transfer, isotope substitution and tunnelling | [PCET](bridge/isotope_pcet.py), [isotope enumeration](bridge/isotope_sweep.py), [fixed-end paths](bridge/instanton.py) |
| Explore excited states and photochemistry | [Electronic transitions](bridge/photophysics.py) and [excited-state paths](bridge/excited_path.py) |
| Evaluate analytic gradients and displaced geometries | [GFN2-xTB](docs/gfn2-xtb.md) with a separately installed libxtb |
| Store work, compare results and resume a project | [Study](bridge/study_api.py) and [tools for AI clients](bridge/study_mcp.py) |
| Render molecular figures in a local JavaScript runtime | [Figure renderer](src/figure.js) and [examples in tests](tests/figure.test.cjs) |

### Local inputs and parallel jobs

The command-line driver accepts the same periodic input and returns JSON. Use a new output path for each run. MPI requires a matching installation of MPI and mpi4py. Optional C code in [gamma_radial.c](bridge/gamma_radial.c) can be built locally for compatible CPUs. The MPI driver uses one numerical thread per process. Check your available memory before increasing the number of ranks.

~~~sh
python -I -B bridge/periodic_neo.py < examples/periodic-neo.json > lih.json
mpiexec -np 2 python -I -B tools/periodic_mpi.py examples/periodic-neo.json > lih-mpi.json
~~~

### AI clients

Launch the following command through a local client supporting MCP over standard input and output. Replace the directory with a private location **outside the repository**. The user controls the directory, compute resources and optional dependencies. Use a dedicated environment and review any executable extension before enabling it.

~~~sh
python -I -B bridge/study_mcp.py --root /path/to/private-studies
~~~

Start with `aether_capabilities`. A Study stores inputs and results between sessions. Record implementation versions, settings, failure reasons and numerical checks as part of the study. Verify the physical interpretation separately.

## Tests

The first four checks use the numerical Python environment. The Γ-point check compares the projected AO pair solver with the full grid calculation for two hydrogen potentials. Native GFN2-xTB tests require the external shared library. The last command uses Node.js.

~~~sh
python -I -B tests/lih_screened_test.py
python -I -B tests/gamma_pairs_test.py
python -I -B tests/ice_rules_test.py
python -I -B tests/gfn2_xtb_test.py
node --test tests/figure.test.cjs
~~~

## Citation and licensing

[CITATION.cff](CITATION.cff) gives the author, repository and software version. [BibTeX](CITATION.bib) and [RIS](CITATION.ris) are also available. Include the exact version or commit, computational methods, dependencies and datasets used in your work.

Original Aether software is available under [Apache License 2.0](LICENSE). See [NOTICE](NOTICE), [third-party notices](THIRD_PARTY_NOTICES.md) and the [PySCF Properties notice](docs/properties-license.md). External engines and their input data have their own terms.
