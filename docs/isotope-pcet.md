# Hydrogen isotope effects, NEO and nonadiabatic PCET

Run checkout commands from `source/` unless specified otherwise.

These calculations answer three separate questions.

- Harmonic isotope replacement asks how a different nuclear mass changes the normal modes, infrared intensities and zero-point energy on a single electronic surface.
- Paired NEO-HF asks how electronic and nuclear densities, kinetic energies and total energies change when selected H or D nuclei are represented quantum mechanically.
- The PCET model asks how prescribed diabatic proton wells, electronic coupling, driving force and solvent reorganization affect a nonadiabatic transfer rate.

All energy and frequency differences are D minus H. The kinetic isotope effect (KIE) is the rate ratio kH/kD. A large KIE does not by itself establish a mechanism. Never add the harmonic isotope shift to the NEO energy change or automatically substitute either for a PCET driving force.

## Run a paired study

Use a Python environment containing PySCF, SciPy and NumPy. In the Kit folder save this input as water-hd.json.

```json
{
  "kind": "ISOTOPE",
  "name": "Water",
  "atoms": [
    {"el":"O","x":0,"y":0,"z":0},
    {"el":"H","x":0,"y":0.757,"z":0.586},
    {"el":"H","x":0,"y":-0.757,"z":0.586}
  ],
  "sites": [2],
  "charge": 0,
  "multiplicity": 1,
  "method": "rhf",
  "basis": "sto-3g",
  "optimize": true,
  "neo": true,
  "cores": 1,
  "memoryMB": 1024,
  "maxSeconds": 600
}
```

Run `python -I -B -X utf8 bridge/isotope_pcet.py water-hd.json`. Without a file argument the CLI reads JSON from standard input. Successful output is one aether.isotope-pcet.v1 object. On error, inspect stderr and the process exit code. From Python at the Kit root use

```python
from bridge.isotope_pcet import calculate
import json
from pathlib import Path
job = json.loads(Path("water-hd.json").read_text(encoding="utf-8-sig"))
result = calculate(job)
print(result["harmonic"]["deltaZpeHa"], result["neo"]["deltaEnergyHa"])
for key, change in result["neo"]["deltaComponents"].items():
    print(key, change)
```

The paired Job Center operation is quantumStudy with the complete ISOTOPE object as job. Use an explicitly paired, idle desktop with a local PySCF engine. Check inspect for the resource limits. An unpaired static site cannot execute the Python molecular calculation itself. The CLI checks the time budget between major electronic solves and before the NEO calculations. Use the desktop supervisor for a hard deadline.

Use 2–24 atoms, H through Ar, closed-shell RHF, total charge −5 to +5 and up to 80 orbital basis functions. Basis options are sto-3g, 3-21g, 6-31g, 6-31g*, 6-31g**, cc-pvdz, def2-svp and def2-tzvp. Enter ordinary H symbols and pass unique one-based indices in sites. All selected atoms are protium in the H calculation and deuterium in the D calculation. For HDO use [2] in the example. For D₂O select [2,3]. NEO-HF permits up to eight quantized hydrogen sites and requires at least one remaining clamped nucleus. For harmonic-only H₂/D₂ set neo to false. Optimize and neo default to true. maxCycle controls the electronic reference and the number of outer coupled NEO iterations.

## Read the paired results

Use the same optimized or supplied geometry for both masses. The clamped RHF electronic energy does not change with isotope. The harmonic calculation reuses one Cartesian analytic Hessian and one dipole Jacobian. Projecting them onto two mass-weighted normal-coordinate bases gives frequencies in cm⁻¹, integrated IR intensities in km/mol and reduced masses in u. Atomic masses are 1.00782503223 and 2.01410177812 u for H and D. Other elements use PySCF average masses. Inspect maxGradientHaBohr, imaginaryCount and warnings before interpreting ZPE, which is one half the sum of positive vibrational quanta. A nonstationary input or imaginary mode requires further investigation.

For ordinary all-electron, real, closed-shell RHF, the IR calculation can reuse the first-order orbital response from the Hessian. The dipole derivative includes nuclear motion and the motion of the atomic basis. The result reports `dipoleDerivative=analytic-CPHF` and a null step. If the response is unavailable, the memory check fails, or the derivative fails translation or rotation checks, the isotope calculation retains the Cartesian central difference at ±0.002 bohr (`central-cartesian`). The separate IR task falls back to differences along normal modes (`central-normal`). Set `AETHER_IR_RESPONSE=off` to reproduce the displacement route.

For small isolated RHF molecules (2–6 atoms), a rigid translation leaves the energy and overlap at fixed orbital coefficients unchanged. In this part of the Cartesian Hessian each block row and column sums to zero. The frequency, IR and H/D routines can omit the centre with the largest orbital basis in this step and recover its blocks by summation. The orbital response still includes every centre. The shortcut excludes density fitting, effective core potentials, DFT, open shells, linear polyatomics and sets of three or more symmetry-equivalent sites. Degenerate modes can rotate under roundoff, affecting individual mode overlaps. Set `AETHER_HESSIAN_SUM_RULE=off` to compute all centres explicitly while retaining analytic dipole derivatives.

The one-based hIndex and dIndex in harmonic.pairs maximize total absolute overlap of Cartesian unit displacements across the two spectra. Check overlap and ambiguous flags for mixed or nearly degenerate modes. The assignment is a numerical correspondence, not a symmetry label.

The NEO calculation uses the same clamped RHF reference as a starting state for each isotope, the existing PB4-D based fixed-center representation and bare nuclear masses. Compare the H and D nuclear density profiles, normalization, rmsA, kineticHa and final nuclearResidual. The NEO energy components sum to energyHa. Nuclear kinetic energy is included in nuclearOneBodyHa. deltaKineticHa is a diagnostic and must not be added again. The selected nuclear basis changes with mass. The NEO result includes density relaxation but omits explicit electron–proton correlation, nuclear exchange and motion of the remaining nuclei. It is a different model from the all-mode harmonic correction.

For the water input above the bundled PySCF calculation yielded a clamped RHF energy of −74.96590119 Ha. H₂O frequencies were 2170.03, 4140.16 and 4391.19 cm⁻¹. HDO frequencies were 1900.84, 3090.30 and 4276.42 cm⁻¹. The harmonic ZPE change was −0.00326646 Ha and the selected-site NEO-HF energy change was −0.01184356 Ha. These small-basis regression values do not validate the model against experiment. Converge the electronic basis and examine the choice of quantum sites before drawing conclusions.

## Run a separate proton-coupled electron transfer model

The PCET-only Python route requires NumPy and SciPy. Use the same CLI with this input, or add just the pcet member to an ISOTOPE request for a parallel model comparison. The parameters below are illustrative and were not obtained from the water calculation.

```json
{
  "kind":"PCET",
  "pcet":{
    "couplingEV":0.001,
    "lambdaEV":0.5,
    "deltaGEV":-0.1,
    "donorCm":3000,
    "acceptorCm":2800,
    "displacementA":0.4,
    "temperature":298.15,
    "levels":24
  }
}
```

In Python, call pcet_rate(parameters) with the inner object. In the browser implementation AetherPCET.calculate(parameters) uses an independent harmonic overlap recurrence. The returned model has H, D, kie, log10Kie, kieFactors and converged fields. The Python CLI nests the model under pcet. Standalone PCET is a local parametric model. No electronic engine derives diabatic surfaces automatically.

- couplingEV is the absolute electronic matrix element in eV, strictly positive and independent of isotope and proton position.
- lambdaEV is the positive classical reorganization energy in eV. Exclude the explicit proton oscillator from this value.
- deltaGEV is the signed acceptor-minus-donor diabatic minimum free energy difference excluding proton zero-point energies, in eV. A negative value is downhill. Subtract the appropriate zero-point difference first if the available input already contains it.
- donorCm and acceptorCm are hydrogen-coordinate harmonic wavenumbers in cm⁻¹. The force constants are held fixed on deuteration, so the D frequencies scale by the square root of the proton-to-deuteron mass ratio.
- displacementA is the distance in Å between proton potential minima along the transfer coordinate. It is not the heavy-atom donor–acceptor distance.
- temperature is in K. levels retains the indicated number of states per well, 2 to 64. Defaults are 298.15 K and 24 levels.

For donor level i and acceptor level j use the gap ΔGij = ΔG + (j+½)ℏωA − (i+½)ℏωD. The initial thermal probability is Pi = (1−exp(−ℏωD/kBT)) exp(−iℏωD/kBT). Each rate contribution is

    kij = (2π/ℏ) |V|² Pi |Sij|² exp[−(λ + ΔGij)²/(4λkBT)] / √(4πλkBT)

The total rate sums transitions between both sets of levels with infinite harmonic thermal normalization. Equal frequencies use displaced oscillator matrix elements. For coincident minima and unequal frequencies, Python evaluates the oscillator generating polynomial in log form, separating the leading power of the frequency contrast. Opposite parity has exactly zero weight. Other displaced unequal wells use Gauss–Hermite quadrature. Rates are in s⁻¹. For values beyond floating-point range, read logarithms. Single-point reports list up to 32 leading channels and their combined coverage. Temperature series omit ranking and retain the full thermal sum and convergence checks.

Tabulated potentials use a bounded cache of four single-well solutions keyed by the complete grid, samples, mass, intervals and level count. Exactly reflected samples on an origin-symmetric grid can share an eigensolve using sine-mode parity. Identical wells use orthonormality to exclude spurious transitions. Rates and populations are evaluated anew.

The decomposition is algebraic. The product of zeroPoint (the ground-to-ground activation-factor ratio), overlap (squared ground-state overlap ratio), population (reactant ground-state population ratio) and excitedChannels (ratio of total-to-ground-channel enhancements) equals kH/kD when the factors are representable. These terms are not independent measurements of a tunneling pathway.

For the example, kH ≈ 1.26130 × 10⁶ s⁻¹, kD ≈ 7.34028 × 10⁴ s⁻¹ and KIE ≈ 17.18327. Check truncationChange against a repeat with eight more levels and omittedPopulation against the exact thermal tail. The numerical flag converged requires changes below 10⁻⁴ and omitted populations below 10⁻⁶ for both isotopes. Also inspect missingOverlapWeight and enlarge the basis to test remote product levels. The Python rateTailBoundPerSecond estimates a conservative absolute tail bound using a maximum activation factor of one. A passed numerical check does not establish validity of the weak-coupling limit.

The rate model assumes a fixed donor–acceptor configuration, separable one-dimensional proton motion and a classical Gaussian solvent. Strong coupling, multidimensional proton dynamics and electronically adiabatic H atom transfer require additional theory. For rapidly equilibrating configurations, see [temperature series](pcet-series.md).

## Anharmonic proton wells and electronic inputs

Use the Python engine or Study with `kind: "PCET"`. The browser recurrence only covers the harmonic case.

```sh
python -I -B -X utf8 bridge/isotope_pcet.py examples/pcet-anharmonic.json
```

In [this job](../source/examples/pcet-anharmonic.json) replace the three arrays in `pcet.protonPotential` with samples from two diabatic proton scans. Use the same geometry, transfer axis and position reference for both. Supply at least nine increasing `positionA` values spanning 0.1–50 Å, with matching `donorEV` and `acceptorEV` energies. Omit `donorCm`, `acceptorCm` and `displacementA`. Each cubic spline is independently zeroed at its interpolated minimum. Check `minimaA` and `interpolationMinShiftEV` for spurious dips between samples. Include the difference of well minima once in `deltaGEV`, excluding the explicit proton vibrational free energy.

The Python engine solves both potentials separately for H and D using a hard-wall sine discrete variable representation (DVR). The output frequencies are the lowest excitation spacings. Select 2–64 `levels` L per well and `intervals` N from max(64, 2(L+9)) to 1024, default 256. The thermal sum uses L² transitions, with populations normalized over L+8 computed donor states. Study extracts `kie`, `log10Kie`, `H.ratePerSecond`, `D.ratePerSecond` and isotope-specific log rates, overlaps and ground-channel free energies.

Check the following before interpreting the rate.

- The L+8 comparison must change the sum by less than 10⁻⁴. The omitted donor population bound must be below 10⁻⁶. The finite-grid estimate `log10RelativeRateTailBound` must be below −4. It uses the first omitted energies, remaining overlap weight and maximum possible Marcus factor for higher levels.
- Halving N and bringing each wall inward by 5% must each change ln k by less than 10⁻⁴ for **both** isotopes. Inspect `gridLogRateChange` and `boxLogRateChange`. Repeat with additional input samples and a wider box for a new system. Numerical tests do not certify interpolation, physical accuracy or the weak-coupling assumption.

The synthetic quartic test at 298.15 K gives kH ≈ 2,837,540 s⁻¹, kD ≈ 664,515 s⁻¹ and KIE ≈ 4.27009. An independent calculation in the test evaluates the polynomials directly with 4,095 interior finite-difference points and checks both rates within 2 × 10⁻⁵ relative. Separate tests check the harmonic limit and thermal detailed balance. These checks have no experimental input.

Two optional parameter estimators work with either type of well. Their inputs and diagnostics appear in `pcet.derivedParameters`.

- Replace `couplingEV` with `gmh` containing the adiabatic `gapEV`, `deltaDipoleD` and `transitionDipoleD`. Use real dipoles projected on a common axis in debye. The two-state coupling is gap × |μ₁₂| / √(Δμ² + 4μ₁₂²). Check that the states are isolated. [Generalized Mulliken–Hush method](https://doi.org/10.1016/0009-2614(95)01310-5)
- Replace `lambdaEV` and `deltaGEV` with `verticalGapsEV`. Supply `donor` and `acceptor` arrays of E(acceptor) − E(donor) in eV, each with at least two equilibrium samples in its own ensemble. For means a and b, λ = (a − b)/2 and ΔG = (a + b)/2. Compare both variances with 2λkBT, check for autocorrelation and conformational mixing and sample at the intended temperature. [Energy-gap response](https://doi.org/10.1021/acs.jpclett.6c02996)

Both estimators require electronic data supplied independently. Generating diabatic states from molecular coordinates and establishing the transfer regime remain separate tasks. [Nonadiabatic PCET tutorial](https://doi.org/10.1063/5.0284337)

## Verification and literature

The development suite checks analytic displaced-oscillator probabilities, equal wells, thermal detailed balance, rate scaling, input validation, the H₂/D₂ mass law, H₂O/HDO mode and NEO accounting. Molecular tests require PySCF. When Node.js is present the suite compares 48 seeded parameter sets with the independent browser recurrence. Agreement tests the implementation of the specified rate model.

- [Hammes-Schiffer, Proton-Coupled Electron Transfer, 2015](https://doi.org/10.1021/jacs.5b04087) discusses the nonadiabatic rate expression and isotope sensitivity.
- [Tutorial on computing nonadiabatic proton-coupled electron transfer rate constants](https://pmc.ncbi.nlm.nih.gov/articles/PMC12646331/) describes parameter estimation and regime checks.
- [Yu, Pavošević and Hammes-Schiffer, 2020](https://doi.org/10.1063/5.0009233) describes nuclear basis sets for multicomponent calculations.
- [NIST hydrogen isotope masses](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H) provides neutral isotope masses. Bare nuclear masses are read from SciPy constants in the Python calculation.
