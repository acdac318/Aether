# Research methods

All paths below start at the repository root. Install the [research engine](README.md) first. The examples use small inputs so you can check the workflow before committing resources to a larger study.

## Nuclear quantum effects

[Water and heavy water](water-hd.md) covers basis refinement, a three-dimensional anharmonic spectrum and independent molecular NEO-HF checks.

[Periodic NEO](periodic-neo.md) treats selected light nuclei and electrons quantum mechanically. Vary the isotope while keeping the geometry and numerical settings fixed. Use the [ice generator](../source/bridge/ice_rules.py) and its [checks](../source/tests/ice_rules_test.py) to examine proton arrangements.

For lithium hydride, [screened exchange at X](lih-screened.md) lets you separate a change in lattice spacing from a mass-dependent electronic response.

## Molecular structure and spectra

Start with [molecular calculations](../source/bridge/jobs.py) for electronic energies and properties. For a sequence of small displacements, a [semiempirical calculation](gfn2-xtb.md) can reuse electronic states and evaluate gradients with a separately installed library.

Use [electronic transitions](../source/bridge/photophysics.py) to explore absorption, then [excited-state paths](../source/bridge/excited_path.py) to study how the geometry changes. The [molecular renderer](../source/src/figure.js) produces figures in a local JavaScript runtime. See its [examples](../source/tests/figure.test.cjs).

## Proton transfer and tunnelling

[Enumerate isotope placements](../source/bridge/isotope_sweep.py), compare [fixed-end tunnelling paths](../source/bridge/instanton.py) and estimate [proton-coupled electron transfer rates](../source/bridge/isotope_pcet.py). Report the assumed electronic coupling and reorganization energy with the rate.

## Automation and parallel runs

The [Study API](../source/bridge/study_api.py) and [MCP interface](../source/bridge/study_mcp.py) store calculation records for later review. To run the same periodic input from a shell, use one of the commands below. Choose a fresh output filename for each run.

~~~sh
python -I -B source/bridge/periodic_neo.py < source/examples/periodic-neo.json > lih.json
mpiexec -np 2 python -I -B source/tools/periodic_mpi.py source/examples/periodic-neo.json > lih-mpi.json
~~~

The parallel driver requires MPI and mpi4py. It uses one numerical thread per process. Check available memory before increasing the process count. The [optional C kernel](../source/bridge/gamma_radial.c) can be built locally on compatible CPUs.

## Run the tests

The first three commands use the numerical Python environment. The fourth requires the [optional molecular library](gfn2-xtb.md). The renderer tests use Node.js.

~~~sh
python -I -B source/tests/lih_screened_test.py
python -I -B source/tests/gamma_pairs_test.py
python -I -B source/tests/ice_rules_test.py
python -I -B source/tests/gfn2_xtb_test.py
node --test source/tests/figure.test.cjs
~~~

## Hybrid quantum calculations

The optional [SQD workflow](../source/bridge/hybrid_run.py) can use existing measurement counts and diagonalize a selected configuration space. [Hubbard models](../source/bridge/hubbard_sqd.py) and [molecular problems](../source/bridge/hybrid_sqd.py) have separate inputs. Remote integrations require your own accounts, approved resources and a configured SSH alias. Keep credentials outside the repository.
