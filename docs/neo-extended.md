# Multicomponent ground states and coupled response

For a worked molecular example, see [H₂O and D₂O](water-hd.md). It compares
the nuclear distributions from two NEO-HF solvers and tests the isotope
shifts of three fundamentals on a separate anharmonic potential.

In **Calculate → NEO · Quantum nuclei**, choose the atoms that should have a spatial density. Count from 1. Leave at least one clamped atom. See [execution and output formats](quantum-study.md).

**Standalone browser** runs a closed-shell NEO-HF single point with one quantum H or D, one worker and up to 64 electronic basis functions in STO-3G, 3-21G or 6-31G. The default uncontracted nuclear basis keeps the four s and three p shells of PB4-D. Check the actual JSON exponents when comparing calculations. Full PB4-D adds d functions and requires the local solver.

The browser first converges a fixed-nucleus RHF reference. It removes the selected point charge and predicts electronic and nuclear densities together. One set of DIIS weights mixes both Fock matrices. Diagonalization restores the occupation and normalization of each subsystem. Small orbital gaps, stalled residuals or a rejected prediction revert to alternating updates. A fresh electronic SCF with empty history checks every accepted update (energy change below 10⁻¹¹ Ha and maximum density residual below 10⁻⁹). After a successful prediction, two consecutive coupled energy changes below 10⁻⁹ Ha and a nuclear residual ‖S ΔP S‖ below 10⁻⁹ are required. The alternating reference uses 80% nuclear mixing and the previous 10⁻⁷ nuclear threshold.

Choose **Compare H/D** in the browser to reuse the clamped calculation once at the same geometry. Each isotope has its own nuclear exponents, mixed integrals and coupled solve. H and D switch the plotted density. JSON contains both results and the difference E(D) − E(H) in Ha. The worker accepts `neoHD` with the usual single-site job. The JS API is `BrowserNEO.solveIsotopes(job)`. Set `neoSolver` to `alternating` for the reference, or `staged` to test a progressively tightened electronic tolerance with projected nuclear mixing. Prediction steps are stored separately under `coupledSCF.predictorTrace`. The main trace contains only fully checked electronic solutions. Recreate the independent 24-case fixed-point data with `python tests/neo_reference101.py`, then run `node tests/neo-coupled101.cjs` to check both solvers with and without WebAssembly.

For an H₂ bond of 0.74 Å with just one nucleus treated quantum mechanically, 6-31G gives RMS radii of 0.095124 Å for H and 0.078517 Å for D. The browser and Aether's Python implementation using PySCF agree within 10⁻⁹ Ha for energy and 10⁻⁹ Å for RMS radius on 12 like-for-like checks covering H₂ and H₂O, either isotope and the three electronic bases. Run `node --test tests/browser-neo.test.cjs` for the reference cases. These measure implementation agreement at fixed geometry and basis. Check model and basis convergence separately before drawing physical conclusions.

**Python with PySCF** supports H/D pairs at the same geometry. Request only the NEO observables with `harmonic=False` to skip the separate harmonic analysis. It remains enabled by default. The selected sites change isotope together. The [joint solver tests](hf101.md) report the verification thresholds, applicability and timings.

```python
import aether_research as ae

result = ae.isotope_study(dict(
    atoms=[dict(el="O", x=0, y=0, z=0),
           dict(el="H", x=0, y=.757, z=.586),
           dict(el="H", x=0, y=-.757, z=.586)],
    sites=[2, 3], basis="6-31g", optimize=False, harmonic=False,
))
print(result["neo"]["deltaEnergyHa"])  # D minus H, at fixed geometry
```

**Desktop with PySCF** supports the following methods. In a standalone browser, **Save input** also exports the job for a local runner.

| Research question | Method | Limits |
|---|---|---|
| How does the spatial distribution change on H/D substitution? | NEO-HF | 1–8 distinct H/D sites, distinguishable Hartree product |
| How much does each pair of particle species contribute at second order? | NEO-MP2 | 1–8 H/D sites, all-electron restricted reference |
| What changes with iterative single and double excitations or perturbative triples? | NEO-CCSD, NEO-CCSD(T) | Up to 8 H/D sites subject to 56 composite spin orbitals, 12 particles including quantum nuclei and a memory preflight |
| How sensitive is the solution to active electronic orbitals? | NEO-CASSCF | One H/D site, memory-dependent singlet active space |
| How does electron–proton correlation affect a proton density? | NEO-DFT | 1–4 H for site-additive epc17-1 or epc17-2. H/D with `epc="none"` or experimental `"mass-epc17-2"`. Electronic PBE0 or B3LYP |
| Which low-energy transitions have substantial nuclear motion? | NEO-TDDFT | Same species and functionals as NEO-DFT. Iterative response up to 320 electronic AOs subject to memory and convergence. Direct mode up to 32 AOs and 304 total transitions |
| How large is the correlation correction in this small finite basis? | NEO-FCI | 1–2 distinguishable H/D sites, singlet product-space memory preflight |

These calculations use a closed-shell singlet reference in a fixed lab frame. Nuclear exchange symmetry and nonadiabatic trajectories are outside this solver. The `optimize` flag refines the clamped ground state first. Set `gradient=True` or `neoOptimize=True` separately to request a multicomponent ground-state gradient or optimization. NEO-TDDFT has no gradients here. Low roots can be mostly nuclear and the requested 1–12 excited states may lie below electronic transitions of interest.

The limits are preflight ceilings. No 320-AO response or 8-site coupled-cluster benchmark has been established. The CPU examples below cover a 43-AO response and a three-site virtual-truncated CC calculation. Review memory usage separately for the electronic grid and library workspace.

## One water molecule, two calculations

The following CPU example quantizes only the first hydrogen. Both energies depend on the selected model. A basis-convergence study and independent measurements are necessary for interpretation.

```python
import aether_research as ae

water = dict(
    atoms=[dict(el="O", x=0, y=0, z=0),
           dict(el="H", x=0, y=.757, z=.586),
           dict(el="H", x=0, y=-.757, z=.586)],
    nuclei=[dict(atom=2, isotope="H")],
    cores=1, memoryMB=768, basis="sto-3g",
)
ci = ae.quantum_study(dict(water, kind="NEO-FCI", roots=3))
print(ci["determinantProducts"], ci["energyHa"], ci["residualHa"])
td = ae.quantum_study(dict(water, kind="NEO-TDDFT", method="b3lyp", roots=6))
for s in td["states"]:
    print(s["excitationEV"], s["oscillatorStrength"], s["protonMetric"])
```

Use `kind="NEO-DFT"` without `roots` for a ground state. For two quantum hydrogens in water, the STO-3G CI dimension is 103,684, above the current limit. The solver rejects that request. NEO-HF can treat both sites at mean field if that approximation suits the research question. To reproduce the two-proton CI case below, use three H atoms at (0,0,0), (0,0,0.87) and (0,0.75344,0.435) Å, charge +1, multiplicity 1, sites 2 and 3 and three excited roots.

## Nuclear basis and isotope models

The default nuclear basis is PB4-D. Supply uncontracted spherical shells as a mapping of hydrogen exponents in bohr⁻². Specify at least one s function and 2–40 functions total, counting p and d degeneracies. Use at most 12 different exponents per shell between 0.85 and 120. Deuteron exponents are multiplied by √(mD/mH). A nearly singular overlap triggers rejection. The basis is shared across sites before mass scaling.

```python
fit = ae.quantum_study(dict(water, kind="NEO-HF",
    nuclearBasis={"s":[3,8,18],"p":[6,15]}, optimizeNuclearBasis=True))
print(fit["basisScale"], fit["basisScan"])
hdo = dict(water, nuclearBasis=fit["optimizedNuclearBasis"],
           nuclei=[dict(atom=2,isotope="H"),dict(atom=3,isotope="D")])
for model in ("none","mass-epc17-2"):
    r = ae.quantum_study(dict(hdo, kind="NEO-TDDFT", roots=3, epc=model,
                             responseSolver="iterative"))
    print(model, r["responseDimension"], r["states"][0]["excitationEV"])
```

`optimizeNuclearBasis` minimizes the NEO-HF or NEO-DFT energy along one common exponent scale between 0.6 and 1.6 within allowed exponent bounds. It also evaluates the original scale and keeps the best converged trial. Test sensitivity to individual exponents and angular momentum separately. Reuse the same optimized basis for both isotopes, other methods and gradients.

`mass-epc17-2` is an experimental ansatz. Each site's energy, potential derivatives and response kernels receive a common factor √(mH/mass) multiplying epc17-2. This equals 1 for H and approximately 0.7072823 for D. It has no fit to deuterium densities or isotope shifts. Examine `epcMassScales` and compare against `epc="none"` and finite-basis CI where feasible. Treat isotope predictions as exploratory.

## Compare energies and spatial distributions

Run the following examples with the water geometry above. An electronic basis expansion changes the total number of composite orbitals substantially. Use the small STO-3G example for a first execution check.

```python
sites = [dict(atom=2, isotope="H"), dict(atom=3, isotope="D")]
hdo = dict(water, nuclei=sites)
mp = ae.quantum_study(dict(hdo, kind="NEO-MP2"))
print(mp["energyHa"], mp["mp2"]["terms"])
response = ae.quantum_study(dict(hdo, kind="NEO-TDDFT", epc="none", roots=4))
print(response["states"][0]["nuclearMetrics"])
cc = ae.quantum_study(dict(water, kind="NEO-CCSD(T)"))
print(cc["ccsdCorrelationHa"], cc["triplesHa"])
cas = ae.quantum_study(dict(water, kind="NEO-CASSCF",
                            activeElectrons=4, activeOrbitals=4))
print(cas["initialCIHa"], cas["energyHa"], cas["orbitalGradientNorm"])
```

For each selected nucleus, choose **Nuclear density · CUBE** in the results panel. The export evaluates the chosen density on a 49³ grid in bohr centered on that nucleus’s centroid, extending at least 0.6 Å or four RMS radii in each direction. Values are probabilities per bohr³. Check the integral over this finite box before quantitative use. Input centers remain listed in the atom table. The CUBE field contains one selected density. The browser implementation `QuantumStudy.nuclearCube(result, index)` takes a zero-based offset into the returned nuclei array. The calculation input uses one-based atom numbers. For NEO-MP2 and the coupled-cluster energies, the exported density is the NEO-HF reference density. The output field `densityMethod` and the CUBE header identify that approximation.

## Algorithm and diagnostics

### Second order and coupled cluster

NEO-MP2 uses all occupied and virtual spatial electronic orbitals and all supplied orbitals per nuclear site (23 for PB4-D). It sums the restricted electron pair term, twice the squared electron–nucleus transition integral divided by the negative sum of excitation gaps, and a corresponding unit-weight term for each distinct pair of nuclei. The result includes `mp2.terms`, the individual `mp2.electronNuclear` and `mp2.nuclearNuclear` contributions and the smallest orbital gap. Small gaps can invalidate perturbation theory.

For coupled cluster, Aether assembles electron alpha, electron beta and each labelled nuclear space into disjoint orbital blocks. Each block conserves particle number. Repulsive electron and nuclear integrals and attractive unlike-charge integrals are combined and antisymmetrized in spin-orbital order. Subtracting one orbital energy per species from its entire block leaves allowed denominators unchanged. This avoids zero denominators from unphysical population-transfer sectors. The [PySCF GCCSD equations](https://pyscf.org/_modules/pyscf/cc/gccsd.html) operate on these transformed integrals. The optional [perturbative triples kernel](https://pyscf.org/_modules/pyscf/cc/gccsd_t.html) includes mixed-species excitations. See also the [Hartree-product multicomponent formulation](https://doi.org/10.1021/acs.jctc.6c01568).

The solver checks the initial spin-orbital MP2 energy against the separate pair implementation and measures forbidden amplitudes after convergence. The threshold for each check is 10⁻⁹. Inspect the triples correction, singles and doubles norms and basis dependence. These are single-reference methods without a variational bound. The PySCF spin-orbital integral interface is version sensitive. The numerical checks used PySCF 2.15.1.

The full canonical virtual space is used by default. An explicit `ccVirtuals={"electronic":2,"nuclear":4}` retains at most two virtual spatial orbitals per electronic spin and four virtual orbitals per quantum nucleus, ordered by canonical energy. The solver preserves every occupied orbital. The separate `fullSpaceMP2` and `discardedMP2Ha` fields estimate sensitivity at second order. The latter is excluded from the CC energy. Avoid cutting through degenerate groups. A finite cutoff may break symmetry and change energies substantially. Increase both caps independently to check convergence.

### Complete active space

The [multiconfigurational NEO approach](https://doi.org/10.1063/1.1494980) is implemented here as a single-state singlet optimization. Choose a positive even number of active electrons with at least one unoccupied active orbital. See [resource checks](cas-resources.md). Initial active occupied orbitals end at the HOMO and initial active virtuals start at the LUMO. The default is CAS(2,2). The nuclear orbital space stays complete. The CI step includes the inactive density in both the electronic and nuclear Hamiltonians. Orbital rotations mix inactive, active and virtual electronic subspaces. An analytic energy gradient uses electronic one- and two-particle and mixed electron–nuclear density matrices and the Fréchet derivative of the orbital rotation exponential. BFGS optimizes the rotations.

The calculation checks energy reconstruction from density matrices, CI residual, orbital gradient norm below 10⁻⁶ and the variational ordering against the initial CI and NEO-HF. Repeat with different active spaces to assess local solutions. A small gradient alone does not establish the global minimum.

Above 320 active products, the CI step uses direct Hamiltonian products within a block Davidson solver. The orbital optimizer uses diagonal curvature estimates from orbital gaps above 14 electronic AOs. Density matrices, integrals and several small-species operators still require dense arrays.

### Singlet multicomponent CI

For n orbitals and k occupied orbitals per spin, the electronic singlet dimension is C(n,k)² − C(n,k−1) C(n,k+1). Aether constructs the null space of S² in blocks of equal spatial occupation. This removes higher spins that can persist under simple alpha/beta transposition symmetry. The number of products equals this dimension times the nuclear basis dimension (23 for PB4-D), multiplied once per site.

The electronic and nuclear Hamiltonians and pair operators are stored separately. Above 320 products the block Davidson solver applies these operators directly to coefficient tensors. Its estimate covers main arrays, with additional process and library overhead possible. Orthogonality, the variational bound against NEO-HF and the full eigenpair residual are checked. Inspect `residualHa`, `solver`, `iterations`, `matvecs` and `estimatedArrayMiB`. A small residual alone cannot exclude missed roots. Increase the requested root count to check clusters. Compare summed intensities across a degenerate subspace. Each nucleus includes natural occupations and the trace of its squared one-particle density in an orthonormal basis.

### Electron–proton functional and response

For eligible fixed-geometry NEO-DFT and NEO-TDDFT jobs, [automatic prediction](neo-dft-fast.md) selects a ground-state solver and checks the proposed densities with a full electronic SCF. Set `neoDftSolver="standard"` for the original nested iteration. The response solver and the electron–proton correlation model remain separate choices.

For x equal to the product of electron and one proton density, the local energy density in atomic units is −x/(2.35 − 2.4√x + cx), with c = 3.2 for [epc17-1](https://doi.org/10.1063/1.4996038) or 6.6 for [epc17-2](https://doi.org/10.1021/acs.jpclett.7b01442), the default. Multiple protons use a site-additive approximation. Each site contributes an individual EPC term. Avoid systems with substantial nuclear density overlap. For a deuteron reference without experimental scaling, specify `epc="none"` explicitly. This choice omits EPC for every site, retaining electronic XC and electron–nuclear Coulomb coupling. Use identical settings for both isotopologues.

The solver evaluates both density derivatives on independent proton-centered grids of 64 radial and 302 angular points out to 5 bohr. A variational proton step with tangent-space Newton refinement accompanies restricted electronic Kohn–Sham iterations. The energy subtracts the expectation of the lagged electron correlation potential and adds the functional once. Require converged electronic SCF, a nuclear metric residual below 10⁻⁷, energy change below 10⁻⁹ Ha and an electron–proton potential residual below 10⁻⁸. Coupled response includes repulsive pairwise nuclear transition integrals. Inspect `nuclearMetrics` by site. The legacy `protonMetric` sums the signed H and D weights.

[Adiabatic NEO response](https://doi.org/10.1063/1.5099093) includes both excitation and de-excitation amplitudes. Aether augments the PySCF singlet A and B blocks with both diagonal epc kernels, the mixed kernel and attractive Coulomb coupling. It rejects unstable A−B and nonpositive squared roots. The original response equations and normalization are checked after Hermitian reduction. Oscillator strengths use the total charge dipole in the length gauge. `protonMetric` is the signed proton contribution to XᵀX − YᵀY. Treat this as a response diagnostic. It is not a probability.

`responseSolver="auto"` uses direct mode through 32 AOs and 304 total transitions. Beyond either threshold, or with `"iterative"`, a paired Davidson search projects A and B on a shared orthonormal basis. PySCF supplies the electronic response action. Tiled grid contractions add the EPC Hessian action. Only mixed and nuclear couplings are stored explicitly. Inspect `responseMatvecs`, `responseSubspace`, `responseDimension` and `residualHa`. An iterative stability test covers the sampled subspace. A small residual does not exclude missed low roots or instabilities. Raise the root count and compare with `"direct"` on reduced models.

Use [`responseSolver="mo"`](neo-td-fast.md) to try the optional molecular-orbital response path. Check `responseKernel` for the method used and `responseFallback` if the standard solver had to take over.

## CPU regression measurements

| Input | Quantity | Observed |
|---|---|---|
| H₂, 0.740 Å, second H quantum, PBE0/STO-3G | NEO-DFT energy | −1.14138574866 Ha |
| Same H₂, PBE0/6-31G | NEO-TDDFT first excitation | 0.6224163 eV |
| Water above, B3LYP/STO-3G | NEO-TDDFT first excitation | 0.65994476 eV |
| Water above, 10 electrons, 4,508 products | NEO-FCI ground energy | −74.97482431697 Ha |
| Water above, one H quantum | NEO-CASSCF(4,4) energy | −74.94687642020 Ha |
| Water, cc-pVDZ, one H quantum | NEO-CASSCF(2,2), 29 iterations | −75.99199463100 Ha |
| LiH, 1.6 Å, STO-3G | NEO-CASSCF(4,6), 2,415 products, checked against NEO-FCI | −7.84438105370 Ha |
| Water, PBE0/def2-TZVP, one H quantum | NEO-TDDFT, 43 AOs, 70 products for 212 transitions | 0.34392295 eV first root |
| HDO, PBE0/STO-3G with experimental mass scaling | NEO-TDDFT, direct and iterative | 0.48935276 eV first root |
| Two parallel H₂ units 2 Å apart, bonds 0.74 Å, quantum sites H, H, D after clamped H | NEO-CCSD(T), STO-3G, virtual caps 2 and 4 | −2.15319490663 Ha |
| Water above, one H quantum | NEO-CCSD(T) energy | −74.97469263759 Ha |
| Water above, two H quantum with PBE0 and epc17-1 | NEO-TDDFT first excitation | 0.62352162 eV |
| HDO above, two quantum sites | NEO-MP2 energy | −74.93405171287 Ha |
| H₃⁺ above, 6-31G, 11,109 products | NEO-FCI ground energy | −1.24384685190 Ha |

Run `python -I -B tests/neo-extended.py -v` and `python -I -B tests/multicomponent_test.py -v` in a CPU PySCF environment. Tests compare singlet operators against PySCF determinant contractions, iterative roots against a dense solve, epc potentials and kernels against finite differences, and an H₂ ground state against an independent AO product assembly. These are internal checks. They establish neither experimental accuracy nor performance relative to another package.

See [paired H/D validation](isotope-audit.md) for nuclear density principal axes, explicit active-space correlation checks, and electronic and nuclear basis sensitivity.
