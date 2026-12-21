# A strongly correlated electronic ring

## Start with a question

Two electrons of opposite spin can share a site. How often do they do so when sharing costs energy? In Aether Desktop choose **Calculate → Crystal properties → Hubbard ring · strong correlations**. Run the [14-site example](../source/examples/hubbard-ring.json), then change the number of sites or enter new U/t values separated by spaces and run again. On the horizontal axis, U is the energy cost of double occupancy and t measures how readily electrons hop to neighboring sites. The vertical axis gives the probability that a site holds two electrons, in percent. The horizontal line at 25% is the noninteracting value at this filling.

At U/t = 2 the calculated probability is 17.7963%. At U/t = 24 it is 0.47464%. This suppression by a factor of about 37.5 is a measure of correlations. One electron per site *on average* still allows fluctuations. A doubly occupied site can coexist with an empty one.

This study solves the uniform one-dimensional repulsive Hubbard model on a finite periodic ring at zero temperature. Hopping is between nearest neighbors, with no flux or site disorder. There is one orbital per site, half filling, and equal populations of the two spins. It is a many-electron model test. It gives no direct timing or error estimate for an arbitrary molecule, a molecular SCF solver, DMRG, ORCA, or a particular material.

## Python API and scope

~~~python
import aether_research as ae

job = {"kind": "hubbardRing", "sites": 14, "uOverT": [2, 4, 6, 8, 10, 12, 16, 24]}
result = ae.hubbard_study(job)
for row in result["rows"]:
    print(row["uOverT"], row["energyOverT"], row["doubleOccupancy"])
~~~

The numerical solver uses NumPy. Choose L = 6, 10, 14, …, 98 sites, and 1–256 values in 0.5 ≤ U/t ≤ 40. The returned rows and table keep the requested order. The graph sorts by U/t. Duplicate ratios reuse a solution within that call. The API reports raw probabilities on a 0–1 scale. Only the graph and summary convert to percent. The fixed-spin dimension is a decimal string to preserve large integers when transferring JSON.

Quantities are dimensionless. `energyOverT` is the total energy divided by t, `energyPerSiteOverT` divides by L again and `kineticOverT` subtracts the mean interaction energy. `localMoment` is the expectation of (n↑−n↓)² at a site. To express ⟨S_z²⟩ in units of ℏ², divide this value by four. `residual` is the infinity norm of the scaled logarithmic Bethe equations. It is not a bound on energy error.

## Why the specialized path is small

The Hamiltonian divided by t is

~~~text
H/t = −Σ(j,σ) [c†(j,σ)c(j+1,σ) + h.c.] + z Σ(j) n(j,↑)n(j,↓)
z = U/t, j+L ≡ j
~~~

We use the finite Lieb–Wu equations in the zero-field singlet ground-state sector. Set n = L/2 and m = (n−1)/2. With the odd spin population required here, the charge quantum numbers are the L consecutive half-integers centered on zero. The spin quantum numbers are the n consecutive integers centered on zero. Use dimensionless spin rapidities a = 4Λ/z and s_j = 4 sin(k_j)/z.

~~~text
k_j − 2π I_j/L + (2/L) Σα atan(s_j − aα) = 0
−2π Jα/L + (2/L) Σj atan(aα − s_j) − (2/L) Σβ atan((aα − aβ)/2) = 0
E/t = −2 Σj cos(k_j)
~~~

Inversion leaves n positive charge roots, m positive spin roots and a fixed zero spin root. The remaining roots are their negatives. For 14 electrons we solve ten coupled nonlinear equations. The numerical path starts from a strong-repulsion estimate, solves the requested points from high to low z, and inserts intermediate points when necessary. It uses an analytic Jacobian and a backtracked Newton step. The accepted roots must be ordered, with charge roots below π. Failed continuation steps are subdivided. Unresolved equations stop the calculation.

For a root vector x and residual vector F, solve (∂F/∂x) x′ = −∂F/∂z. By the Hellmann–Feynman relation the site-averaged double occupancy is (1/L) d(E/t)/dz. This second observable tests the state beyond its energy. The sweep checks energy monotonicity and concavity. Independent sparse tests cover up to 14 sites. The checks at larger sizes concern the equations, derivatives and continuation only.

## Independent comparison

The reference constructs the Hamiltonian in a spin-resolved site occupation basis. At 14 sites this basis has C(14,7)² = 11,778,624 configurations. With the creation operators grouped by spin, the closing hop carries a sign (−1)^(n−1) = +1 before the kinetic minus sign. All hopping entries are nonpositive and the configuration graph is connected. The ground state can be taken strictly positive. Its coefficients are invariant under simultaneous translations, reflection, and interchange of spin strings. The comparison uses those permutations to form 211,514 unit-normalized orbit sums. Matrix elements between orbits i and j are hopping counts out of one representative of i toward j multiplied by −√(|i|/|j|).

The reference checks Hermiticity and solves for the smallest eigenvalue by SciPy's sparse Lanczos method at tolerance 10⁻¹². It measures double occupancy directly in the eigenvector. The same sparse basis is used for all ratios in a sweep. Each subsequent point reuses the preceding converged vector. The maximum eigenpair residual norm was 5.42 × 10⁻¹² or less across the 14-site eight-point sweep. The vector and the root solver have different definitions of residual. We compare energy and double occupancy directly.

Tests on 6 and 10 sites additionally retain the entire fixed-spin basis. At 6 sites we also compare the energy and two-particle density matrix from an independent PySCF FCI calculation at U/t = 2, 8 and 24. Tests include numerical derivatives of the Jacobian and the energy, continuation at the input limits for all 24 permitted sizes, and rejection of unsupported settings.

## Measured times

One CPU thread, Windows, Python 3.13.12 x64 on an ARM64 host, NumPy 2.4.4 and SciPy 1.17.1. The [measurement record](hubbard-ring-benchmark.json) contains individual times, versions, input, output rows, source hashes and errors. The test warms both libraries on a six-site case, alternates solver order and restarts each sweep three times. Imports, file I/O and rendering are excluded. The Aether times include validation, construction of the equations, all intermediate ratios and preparation of the graph and table. The conservative ratio divides the reference time with its initial basis construction excluded by the entire Aether calculation time.

| Sites | U/t | Reference total, ms | Lanczos after setup, ms | Aether, ms | Ratio after setup |
|---:|---|---:|---:|---:|---:|
| 6 | 8 values | 10.545 | 8.974 | 9.484 | 0.95× |
| 10 | 8 values | 55.286 | 48.312 | 10.232 | 4.72× |
| 14 | 8 values | 9019.831 | 8376.236 | 19.938 | 420.12× |
| 14 | 12 only | 2619.810 | 1914.499 | 1.496 | 1279.66× |

Each time column is a median. For the 14-site sweep, including the reference basis construction gives 452.41×. The individual Aether times spanned 9.345–20.492 ms, and the Lanczos times after setup spanned 7.139–9.071 s. The maximum absolute discrepancies were 1.69 × 10⁻¹³ in E/t and 1.25 × 10⁻¹⁴ in double occupancy. Peak process working set across both methods and all four comparisons was 216.2 MiB. On six sites the reduced Lanczos solver was slightly faster once the basis was available. Machine load and the chosen reference algorithm matter. These are local timings of a specialized solver exploiting integrability.

## Reproduce

From the repository or extracted kit, with NumPy and SciPy installed, run the following. Install PySCF in the same interpreter for the optional FCI control.

~~~sh
python tests/hubbard_ring_test.py -v
python tests/hubbard_ring_test.py --benchmark --sites 6
python tests/hubbard_ring_test.py --benchmark --sites 10
python tests/hubbard_ring_test.py --benchmark --sites 14 --single
python tests/hubbard_ring_test.py --benchmark --sites 14
~~~

The reference intentionally limits full-space diagonalization to 10 sites and orbit-space diagonalization to 14. The measurement record combines four runs of the benchmark function, with a separate operating-system query for peak process memory. To change filling, introduce flux, vary the hoppings, or study finite temperature, use a solver that supports those changes. The selected ground-state branch and symmetry proof depend on these constraints.
