# GFN2-xTB for isolated molecules

## Native dependency

Aether calls the [libxtb C API](https://xtb-docs.readthedocs.io/en/latest/capi.html) in the worker process. The Hamiltonian, parameters, SCC and analytic energy gradients are implemented by [xtb](https://github.com/grimme-lab/xtb), distributed separately under its own license. Cite [Bannwarth, Ehlert and Grimme, JCTC 2019](https://doi.org/10.1021/acs.jctc.8b01176). The previous external conformer search remains separate.

Install a shared library matching the Python worker architecture, e.g. libxtb6 on supported Debian/Ubuntu versions or the conda-forge xtb package. An executable alone is insufficient. If outside standard library locations, set the host environment variable AETHER_XTB_LIBRARY to the absolute shared-library filename before starting the worker. Its loader must find BLAS, LAPACK and the other runtime libraries. Use trusted local libraries and standard parameter files. Jobs cannot provide an executable or library path. Use one OpenMP and one BLAS thread per worker. In a direct Python process set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1 before launch. Prefer separate Study processes to concurrent threads with Fortran runtimes.

## Examples

```python
import aether as ae
atoms = [dict(el="O",x=0,y=0,z=0), dict(el="H",x=0,y=-.757,z=.587),
         dict(el="H",x=0,y=.757,z=.587)]
r = ae.gfn2_xtb(atoms)
print(r["energyHa"], r["gradientHaBohr"])
s = ae.Study("Small displacements")
job = dict(kind="gfn2Xtb", atoms=atoms, task="hessian", verify="all",
           coordinates=[dict(atom=1,axis="y"), dict(atom=2,axis="y")])
record = s.run(job)
assert record["status"] == "complete", record["error"]
print(record["result"]["hessianHaBohr2"])
```

MCP Study accepts the same request in aether_run. A direct JSON example is source/examples/gfn2-xtb.json. Run from the repository root with a native-capable Python worker.

```text
python -I -B source/bridge/materials_study.py < source/examples/gfn2-xtb.json
python -B source/tests/gfn2_xtb_test.py
python -B source/tools/gfn2_check.py /absolute/path/to/xtb
```

## Calculation details

Atoms use el, x, y, z in Å. For molecular systems H through Rn only. Charge and multiplicity default to 0 and 1. The underlying spin treatment is the native GFN2 model with multiplicity minus one unpaired electrons. It does not resolve spin couplings. Electronic temperature defaults to 300 K, SCC accuracy to 0.001 (smaller is tighter), maxCycles to 250. Coordinate indices start at zero. Step size defaults to 0.001 bohr. A fixed rigid rotation avoids axis-alignment artifacts in out-of-plane derivatives observed with libxtb 6.7.1. Aether transforms vectors back to the input frame.

- gradient returns the total energy in Ha, analytic derivatives in Ha/bohr, charges in e and dipole in e bohr.
- batch returns energy and full gradient at both signs of each displacement.
- hessian builds the selected square block from two analytic gradients per coordinate. It reports the raw maximum antisymmetry and the symmetrized matrix in Ha/bohr². Check step size and SCC thresholds. Raw antisymmetry above 0.0001 Ha/bohr² triggers a warning and Study exclusion.
- reuse defaults to true. Each point receives a separate copy of the central wavefunction and a new SCC solve. verify=sample checks the first pair against fresh guesses, all checks every point, none skips these tests. Errors above 1e-8 Ha or 1e-6 Ha/bohr stop the job. Set reuse=false to start each displacement from a fresh guess.
- memoryMB is a workspace estimate. maxSeconds is checked between evaluations. The Desktop and Study workers also enforce outer deadlines. Avoid changing the library or parameter files during a study.

These checks concern numerical consistency of an approximate molecular method. Use independent electronic-structure calculations for quantitative conclusions. Inspect both signs and compare several step sizes before using a Hessian for frequencies.
