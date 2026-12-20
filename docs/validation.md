# Evidence for the isotope calculations

| Question | What the test measured | Inspect it |
| --- | --- | --- |
| Do two codes give comparable isotope energies? | Seven matched restart sequences on periodic water, LiH and ice Ic. The largest disagreement in the D minus H total energy per substituted site was below 0.635 meV. | [CP2K and Aether inputs and outputs](../source/paper/README.md) |
| Could a workstation hold the ice calculation? | The 192-atom cell contains 128 quantum nuclei. Inspect the grid, memory, process count and elapsed time together. | [Ice Ic record](periodic-speed-83.json) |
| Do independent molecular energies agree? | 1,098 browser-engine single points compared with PySCF 2.15.1. The archived run reported zero failures and a maximum absolute difference below 5.77 × 10⁻¹⁰ Ha. | [Comparison](reference-check.json) · [input database](reference-db.json) |
| Can the Python solver reproduce another code? | 16 matched molecular cases agreed with saved Psi4 results. The remaining LiF case exposed different radial basis functions. | [Inputs and outputs](molecular-crosscheck.json) · [new results](psi4-recheck.json) · [recompute and compare](../source/tests/molecular_crosscheck_test.py) |
| Does the predicted shift depend on band sampling? | Vary the mesh and separately change which states enter the gap. These are two distinct tests. | [Read the spectra](../source/paper/read_gap.py) |

The independent CP2K comparison uses Γ-point total energies, bare hydrogen and s-type nuclear functions. Each engine starts the isotope runs from its own clamped solution. This comparison checks the **change in total energy**. It cannot establish the accuracy of the optical gap.

## Why the sign changes

A gap measured at a single wave vector can miss the highest occupied or lowest unoccupied band elsewhere in the crystal. In the archived LiH mesh sequence the calculated D minus H gap change varies as follows.

| Self-consistent mesh | Gap change in meV |
| --- | ---: |
| Γ | −250.122 |
| 2 × 2 × 2 | +74.597 |
| 3 × 3 × 3 | +88.173 |
| 4 × 4 × 4 | +106.399 |

A second test holds the converged 4 × 4 × 4 calculation fixed. Reading only Γ and then the full mesh from the same spectra isolates the effect of band-edge selection. Run both checks from the repository root with the Python standard library.

~~~sh
python -I -B source/paper/verify.py
python -I -B source/paper/read_gap.py
~~~

The mesh series is a sensitivity test. Agreement of one shift with a measured value does not establish convergence in electronic basis, screening, nuclear basis or k points. The historical nuclear functions were centered at the fixed sites and contained only s functions. The angular check described in the [supporting information](Aether-manuscript.pdf) tests one augmentation at the same cubic geometry. For lower-symmetry sites, test angular flexibility and center placement separately.

## Check the state after SCF

The [historical calculation](../source/history/molecular-crosscheck) and [current solver](../source/bridge/aether_scf.py) are checked separately against the same saved Psi4 rows. The comparison checks the basis definitions as well as energies and gradients. In particular, two programs can use the name cc-pVDZ while assigning different lithium d exponents. The unmatched LiF row is a control for this situation.

An extrapolated Fock matrix can meet the stopping criteria while its final unshifted update misses them. In the stretched nitrogen RHF case at 3.10 bohr, the energy agreed but the final orbital gradient slightly exceeded 10⁻⁸. Aether can continue once from the last density within the original iteration budget. It checks the occupied space and the final residuals again. The [regression tests](../source/tests/scf_verification_test.py) check these safeguards. An unstable restricted solution can still satisfy the SCF equations.

## Run the tests

Install the core test dependencies at the root and run the numerical checks. The archived numerical records are available even if a large calculation is beyond your machine.

~~~sh
python -m pip install ".[test]"
python -m pytest -q source/tests
python -I source/tests/check_readme_periodic.py
python -I source/tools/verify_evidence.py
~~~

To include local Qiskit circuits, install the optional extra in the same environment. These tests require no quantum service credentials.

~~~sh
python -m pip install ".[test,quantum]"
python -m pytest -q source/tests
~~~

The [benchmark index](BENCHMARKS.json) records the source of each result. The offline checker validates file paths and stored digests. It also recomputes 1,098 energy differences from the paired browser and PySCF numbers. The browser values were regenerated for this candidate and checked against the saved independent reference calculations. The other files span several historical versions. A checksum identifies the recorded data and cannot show that a model describes the experiment.

The [molecular NEO-HF timing study](neo-scan.md) reports single calculations and complete H/D scans separately. To check the results of a multiprocess scan locally, run `python source/tests/neo_scan_test.py` after installation.

For additional method-specific evidence see the [molecular benchmark](comparison-benchmark.md), [active-space comparisons](method-comparison-check.json), [periodic projection tests](pbc101.md) and [molecular NEO checks](hf101.md).
