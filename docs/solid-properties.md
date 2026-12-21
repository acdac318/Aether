# Solid-state properties

Use these workflows to assess trends, identify missing inputs and check convergence. Each calculation accepts one JSON object with `kind="solidProperties"` and one of four tasks. The examples contain illustrative parameters. A plot built from an example is a model calculation.

## Start with a question

| Question | Job | Additional data needed for a material |
| --- | --- | --- |
| How do transport coefficients change with temperature? | [transport](../source/examples/solid-transport.json) | A regular 3D energy grid or a Wannier Hamiltonian, plus a relaxation time and carrier condition |
| Which charge is stable at a chosen Fermi level? | [defects](../source/examples/solid-defects.json) | Matched host and defect energies, reservoir chemical potentials, alignment and charge corrections |
| Does a gapped plane carry a Chern number? | [topology](../source/examples/solid-topology.json) | A periodic orthonormal Hamiltonian such as a Wannier90 HR file |
| What changes when spin–orbit and exchange strengths compete? | [magnetism](../source/examples/solid-magnetism.json) | An applicable single-site p-shell basis and calibrated hopping, exchange and SOC parameters |

For command-line use, pipe an example through the Python interpreter with NumPy installed. Run from the Aether directory. PowerShell 7 accepts this form.

```powershell
Get-Content examples/solid-topology.json -Raw | python -I -B -X utf8 bridge/solid_properties.py > result.json
```

Local Python can use all four calculations. For example, take the existing diamond input through periodic DFT and a transport sweep. The deliberately tiny k mesh below checks software integration. It is severely under-resolved for a carrier study.

```python
import json, runpy
from pathlib import Path
solid = runpy.run_path("bridge/solid_properties.py")["calculate"]
bands = runpy.run_path("bridge/bands.py")["calculate"]
spec = json.loads(Path("examples/diamond-bands.json").read_text())
crystal = bands(dict(spec, mesh=[3,3,3], integration="multigrid", path=[], cores=2))
sweep = solid(dict(kind="solidProperties", task="transport", bands=crystal,
                   temperaturesK=[100,300,500], tauFs=10, dopingCm3=1e19))
print(sweep["table"], sweep["warnings"])
```

Every result includes a `summary`, a `chart`, a `table`, warnings, a sorted-JSON input digest and task-specific numerical arrays. Store the input alongside the result. The bridge reads no user-supplied paths. It limits JSON input to 8 MiB. The application or MCP transport may impose a lower limit. Use standard input directly for larger jobs.

## Carrier mobility and electrical conductivity

Choose one source.

1. Supply `bands` containing a converged `aether.bands.v1` result. The transport calculation reads the full Γ-centered mesh and excludes path points. It uses centered energy differences with periodic wrapping and the full lattice matrix. It assumes spin degeneracy two. Each direction requires at least three points. A 2×2×2 band plot cannot determine a centered derivative.
2. Select `model="cubic"` with the fields in the example. This is a pair of cosine bands separated by `bandGapEV`, with the conduction minimum at zero. Positive hopping magnitudes are in eV. Cell length is in Å.
3. Select `model="wannier90"`. Supply `hrText`, `mesh`, `cell` in row-wise Å, `occupied` giving the nominal number of occupied bands and `spinDegeneracy` equal to 1 for a spin-resolved Hamiltonian or 2 for an unsplit one. The velocity uses the diagonal expectation of the Fourier Hamiltonian derivative. At degeneracies the derivative can depend on the chosen eigenbasis.

Supply `tauFs` as a positive constant relaxation time. Select either a fixed `chemicalPotentialEV` in the same energy gauge as the bands, or a signed net `dopingCm3`. Positive values specify excess electrons. For doping, a bisection solves n−p at each temperature in `temperaturesK`. Doping mode requires an insulating reference and a sufficient band window. A bands result without either setting uses its Fermi estimate and reports that choice.

Writing A for the real-space lattice rows and q for fractional k coordinates gives v = (∂E/∂q) A / (2πℏ). For one cell of volume V, spin multiplicity g and N uniformly weighted k points, the conductivity is

```text
σ = e² τ g / (N V) ∑ v ⊗ v (−∂f/∂E)
```

Energies in the derivative are converted to joules. The output `records` holds 3×3 tensors `conductivitySm` in S/m and `conductivityPerTauSI` in S/(m s). For separated carriers, partial conductivities divided by e times the corresponding carrier density give mobilities `electronMobilityCm2Vs` and `holeMobilityCm2Vs`. Mobilities are withheld for densities below 10⁻⁶ cm⁻³ or touching or overlapping bands. The table averages equal trace/3. Check dense grids, velocity degeneracies and empty-band truncation before comparing numbers. The constant τ is a model input. The calculation does not derive scattering from electron–phonon matrix elements, resolve intervalley scattering or predict a Hall mobility. A vacuum slab diluted by a supercell height needs a separate sheet-conductivity convention.

See [Madsen, Carrete and Verstraete on semiclassical transport](https://www.sciencedirect.com/science/article/pii/S0010465518301632) for the broader formalism. Here the available sources use finite differences or direct Hamiltonian derivatives.

## Defect formation energies

For a single defect identity, give one lowest-energy state per integer charge q and define Δn = atoms in defect − atoms in host. All energies use eV per matched supercell, except reservoir chemical potentials in eV per atom. Positive charge means electrons removed.

```text
Eform(q,EF) = totalEV(q) − hostEV − ∑ Δnᵢ muEVᵢ
              + q (vbmEV + EF + alignmentEV) + correctionEV
```

The `fermiEV` sweep runs from the valence-band maximum (0) to `gapEV`. Charged states require an explicit alignment, an explicit correction and a positive host gap. If a method already includes potential alignment in its correction, set `alignmentEV` to zero and document the choice. Never count it twice. The code constructs the lower envelope and reports thermodynamic crossings inside the gap, including negative-U transitions. The example uses synthetic oxygen-vacancy energies. The stable charge switches at 1.1 and 1.5 eV above the VBM.

For **neutral** defects, two saved Aether calculations can replace manually entered totals and compositions.

```python
host = json.loads(Path("host-result.json").read_text())
vacancy = json.loads(Path("vacancy-result.json").read_text())
r = solid(dict(kind="solidProperties", task="defects",
               hostBands=host, defectBands=vacancy, muEV={"O": mu_O}))
```

Set `mu_O` from the chosen reservoir calculation. The comparison checks the cell, k mesh, integration, FFT grid, basis, functional, pseudopotential and engine. It requires precisely the reservoir species added or removed. Check ionic relaxation, spin, finite size, host stability, elemental references and competing phases independently. No dielectric image-charge correction is generated. See [Freysoldt et al. on first-principles point defects](https://doi.org/10.1103/RevModPhys.86.253).

## Berry curvature and Chern number

The sample uses a [Qi–Wu–Zhang-type model](https://doi.org/10.1103/PhysRevB.74.085308) with H = t sin(x) σx + t sin(y) σy + [massEV + t cos(x) + t cos(y)] σz and t = `hoppingEV`. x and y equal 2π times reciprocal fractions. Only the lower band is occupied.

A user-supplied, possibly spinor, Wannier Hamiltonian can instead be evaluated at a selected fractional `planeKz`.

```python
hr = Path("seedname_hr.dat").read_text()
result = solid(dict(kind="solidProperties", task="topology", model="wannier90",
                    hrText=hr, occupied=2, grid=32, planeKz=0.0))
print(result["chernNumber"], result["directGapEV"], result["warnings"])
```

The mesh is an even square of side 8–64. In each occupied subspace use the normalized determinant of the neighboring-frame overlap to form oriented plaquette phases. Our convention is A = i⟨u|∂u⟩ with increasing k₁ followed by k₂. `berryFlux[i][j]` is minus the argument of the link product in radians, `berryCurvature` divides by plaquette area in fractional coordinates. For a curvature in Å² along the plane normal divide this array by |b₁ × b₂| with reciprocal vectors in Å⁻¹ including 2π. Integrating the flux over the plane and dividing by 2π gives the signed Chern number per represented subspace. This implementation follows the [Fukui, Hatsugai and Suzuki lattice construction](https://doi.org/10.1143/JPSJ.74.1674) with the sign convention stated here.

A sampled gap closure or singular overlap stops the calculation. A half-grid mismatch, small overlap or phase near the branch cut withholds the integer. Inspect `rawChern`, `coarseChern`, `minimumOverlap`, `maxPlaquettePhase` and the direct and indirect gaps. Test several grid densities and neighboring planes. Agreement alone cannot exclude a missed off-grid node. A plane Chern number does not classify the full 3D solid or determine a time-reversal Z₂ index.

## Magnetism and spin–orbit coupling

In a real Cartesian p orbital basis with two spin components per orbital, the Hamiltonian is

```text
H = H₀(k) + λ L·σ/2 − I m σz/2 + μB B (Lz + σz)
m = ⟨σz⟩
```

Use `socEV` for λ, `stonerEV` for I, `fieldT` for B in tesla and `electrons` between 0 and 6 per site. The `p-shell` model has simple cubic nearest-neighbor σ and π hoppings. For a calibrated spin-independent Hamiltonian set `model="wannier-p"`, supply `hrText`, set `orbitalOrder=["px","py","pz"]` and remove `sigmaEV`, `piEV`. This requires precisely one real, unrotated Cartesian p shell per cell before SOC or exchange. A general spinor HR already containing SOC is unsuitable for adding the local p operator a second time.

The solver fixes the electron count at each iteration, tries zero and saturated positive and negative spin-polarization seeds and selects the lowest converged free energy. The free energy includes the Stoner double-counting term +I m²/4. The table includes residuals and failed branches. The chosen moment is −⟨Lz + σz⟩ in μB/site. The six dispersion curves use E−μ. `spinZPauli` gives the projection on each sampled eigenvector. The model omits noncollinear exchange, multiple magnetic sublattices, itinerant orbital magnetization and self-consistent relativistic DFT. See [a tight-binding example with exchange, SOC and external fields](https://doi.org/10.1088/1361-648X/acef9b) for related ideas.

## Wannier input limits

Use the [Wannier90 hr.dat convention](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/files/) with a comment, number of orbitals, number of translations, degeneracies and all R, m, n, Re H, Im H entries. Interpolation evaluates ∑ exp(2πi q·R) H(R)/deg(R) in eV. Each block must have its Hermitian partner. The parser limits inputs to 48 orbitals, 8,192 translations and 85,000 entries. The work bound also depends on the mesh. Use files intended for direct degeneracy weighting. Pair-dependent wsvec shifts and position matrices are unsupported. The curvature is that of an orthonormal periodic orbital model. Orbital embedding can affect its local distribution.

## Verification

Run `python -I -B -X utf8 tests/solid_properties_test.py -v`. Set `AETHER_SOLID_SMOKE=1` to include two periodic checks. The analytic suite covers the non-Abelian gauge, bulk gap closings, SOC atomic doublet/quartet splitting, magnetic branch symmetry, negative-U crossings, a low-density Drude limit, a nonorthogonal velocity tensor and the centered-stencil factor.

On Windows with PySCF 2.15.1 the tiny 3×3×3 LDA diamond integration returned a 6.25842 eV mesh gap and mean σ about 0.019 S/m at 300 K for n−p = 10¹⁹ cm⁻³ and τ = 10 fs. The extremely coarse sampling is unsuitable for a physical conductivity. A neutral removal test compares periodic H₄ and H₂ in a 4 Å cube with the H chemical potential set to half the H₂ cell energy. It checks the signed energy identity (2E₂ − E₄) and warns about its negative value. This reference is only a numerical consistency check.
