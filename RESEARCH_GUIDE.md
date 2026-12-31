# Choosing a method

Choose an observable and units before choosing a solver. Read aether_capabilities and estimate a single representative point. Null duration means the matching timing is unknown. Check memory per worker, wall time, threads, parallel support and backend availability. Retain accuracy settings when reducing concurrency.

For periodic isotope effects, compare identical structures, exchange-correlation functional, pseudopotential, basis, k mesh and grids. Distinguish an electronic gap from an optical transition. For molecular transfer, separate equilibrium isotope shifts, tunnelling splittings and kinetic rates. For mixed engines, preserve each input, version and raw output. Match charge, spin, geometry, units and energy conventions before taking a difference. Verify externally supplied files and pseudopotentials independently.

## Molecular NEO decision guide

Start with the observable. The 9 Study methods solve different problems.

| Question | Start here | Decisive comparison |
|---|---|---|
| Where does a hydrogen nucleus sit? | NEO-HF | Compare H and D widths, then test NEO-DFT and a correlated CI density. |
| Which excited state moves the nucleus? | NEO-TDDFT | Compare transition strength and nuclear character with NEO-CASCI or NEO-FCI. |
| Does correlation change an energy difference? | NEO-MP2 | For a stable single reference, test NEO-CCSD followed by NEO-CCSD(T). |
| Are nearly degenerate orbitals important? | NEO-CASCI | Enlarge the active space, allow one-site NEO-CASSCF relaxation, then compare with a small NEO-FCI reference. |
| Is the target a crystal or a rate? | periodicNEO, localNEO or PCET | Molecular energy changes alone cannot give a periodic band gap, tunnelling splitting or rate. |

Use the exact METHODS.json job template as the spec in aether_plan or aether_run. The decision object gives the selection rules. Only send the template to the solver. Replace the example geometry, charge and quantum sites together. Use angstroms, closed-shell singlets, one-based indices of distinct H atoms and isotope H or D. Leave a clamped anchor. Keep the isotope label in nuclei, leaving the element H in atoms.

For a first H/D comparison, duplicate NEO-HF, change only nuclei[0].isotope from H to D and compare nuclei[0].rmsA in angstroms at fixed geometry. Check both converged flags, normalization, trace and warnings. Record D minus H. The clamped-to-quantum difference answers another question. If a result changes sign when enlarging a basis, report it as unresolved.

### Resource checks and sample costs

The templates use H₂ at 0.74 Å, one quantum H, 3-21G for FCI and both active-space examples, STO-3G otherwise, and the default PB4-D nuclear basis, one core, 1024 MB and 120 s. These are setup checks. For a real single point, test `6-31g**` and `cc-pvdz` where size permits, then vary nuclear exponents independently. Keep H and D on matching bases and EPC settings. For D in either DFT route use none or experimental mass-epc17-2 for both partners.

The first three numerical columns are independent input ceilings. Memory and particle checks may reject smaller jobs. The last two are single cold runs of these tiny examples including solver imports, on Windows x64 Python. Peak working set includes libraries. Do not rank methods by these times or extrapolate them to a larger molecule. An unmeasured entry means no matching pilot. Use aether_estimate with your own structure and time a representative point before sweeping.

| Study kind | Quantum sites ≤ | Atoms ≤ | Electronic AOs ≤ | Seconds | Process MiB |
|---|---:|---:|---:|---:|---:|
| NEO-HF | 8 | 48 | 320 | unmeasured | unmeasured |
| NEO-DFT | 4 | 48 | 320 | unmeasured | unmeasured |
| NEO-TDDFT | 4 | 48 | 320 | unmeasured | unmeasured |
| NEO-FCI | 2 | 24 | 80 | unmeasured | unmeasured |
| NEO-CASCI | 2 | 24 | 80 | unmeasured | unmeasured |
| NEO-CASSCF | 1 | 24 | 80 | unmeasured | unmeasured |
| NEO-MP2 | 8 | 24 | 80 | unmeasured | unmeasured |
| NEO-CCSD | 8 | 24 | 80 | unmeasured | unmeasured |
| NEO-CCSD(T) | 8 | 24 | 80 | unmeasured | unmeasured |

- For n electronic basis functions, q selected sites and p nuclear functions per site (PB4-D has 23), the common array estimate starts with (q+1)n²p² + q(q−1)p⁴/2 FP64 values. Multiply by 8 for bytes. The overall array check allows 70% of memoryMB after rounding up to MiB. This estimate excludes runtime overhead.
- For CI with e electrons in a orbitals, let k=e/2. The singlet count is C(a,k)² − C(a,k+1)C(a,k−1). Multiply by p^q for the nuclear product dimension. The CI array check also applies an 80% limit. The roots parameter counts excited states, up to 12, with the CI ground state additional.
- For CC, M = 2 × retained electronic spatial orbitals + q × retained nuclear orbitals per site. M ≤ 56, electron count + q ≤ 12 and 7 × 8 × M⁴ bytes must fit below 80% of memoryMB in MiB. Optional ccVirtuals.electronic and ccVirtuals.nuclear count virtuals only.

### NEO-HF

**Use** Map a ground-state H/D density or screen which hydrogen bonds deserve a correlated calculation.

**Reasons to reconsider** The conclusion depends on electron–nuclear dynamical correlation, concerted motion of correlated nuclei or a rate. Each nucleus occupies its own orbital in a product.

**First calculation** Select one transferring H. Run the same coordinates with isotope D. Compare the centroid and width before adding a second site or optimizing nuclear exponents.

**Template options** `{"method":"rhf","basis":"sto-3g"}`

**Cost and memory** Alternating electronic and nuclear mean-field solves. Budget for the mixed and nuclear pair blocks even with direct electronic SCF.

**Inspect** `trace`, `nuclei[].normalization`, `nuclei[].centroidA`, `nuclei[].rmsA`

**Next check** For a density, test NEO-DFT with an appropriate EPC control. For an energy, measure the size of the correction with NEO-MP2.

### NEO-DFT

**Use** Test whether a local electron–proton correlation (EPC) functional changes proton localization or a ground-state energy difference.

**Reasons to reconsider** Strongly overlapping nuclear densities would compromise site additivity. Standard epc17-1 and epc17-2 accept H only. A mass-scaled prediction for D is experimental.

**First calculation** On H, pair pbe0 and epc17-2 with a second pbe0 run using epc=none. For a matched H/D series use none on both first. Test mass-epc17-2 on both separately.

**Template options** `{"method":"pbe0","basis":"sto-3g","epc":"epc17-2"}`

**Cost and memory** Hybrid electronic SCF plus grid integration. The preflight includes (2q+3) × 64 × 302 × (n+p) additional FP64 values. Compare grid normalization at each site with EPC enabled.

**Inspect** `epFunctional`, `components.epcHa`, `epGrid.normalization`, `nuclei[].rmsA`

**Next check** Vary electronic basis and b3lyp versus pbe0 separately. For two or fewer sites, benchmark the density with NEO-CASCI or NEO-FCI on a small model.

### NEO-TDDFT

**Use** Assign vertical singlet excitations and distinguish a low nuclear mode from a bright electronic transition.

**Reasons to reconsider** A real-time trajectory, an excited-state gradient, a triplet or strong double-excitation character is essential. The linear response kernel is adiabatic.

**First calculation** Converge NEO-DFT first. Match its XC, EPC and basis. Start with roots=3 if the response space allows it and responseSolver=auto. Identify roots by character across substitutions.

**Template options** `{"method":"pbe0","basis":"sto-3g","epc":"epc17-2","roots":3}`

**Cost and memory** Response dimension L = occupied × virtual + q(p−1). Auto uses the iterative solver above 32 electronic AOs or 304 transitions. Direct matrices grow as L². Iteration still stores mixed AO blocks.

**Inspect** `responseSolver`, `responseDimension`, `states[].excitationEV`, `states[].oscillatorStrength`, `states[].protonMetric`, `residualHa`

**Next check** Increase roots around crossings and compare iterative with direct on a smaller case. Compare low singlet states against NEO-CASCI or NEO-FCI. The signed proton metric is not a probability.

### NEO-FCI

**Use** Obtain a small finite-basis singlet reference for a correlated nuclear density, a correlation energy or a set of low states.

**Reasons to reconsider** The product space is too large, nuclear exchange symmetry matters, or the objective needs a basis-limit result from a single run.

**First calculation** Use one quantum site, the smallest electronic basis with a virtual orbital and roots=1 to evaluate the first gap. Add roots for close states. Use the supplied three-root example to check setup.

**Template options** `{"method":"rhf","basis":"3-21g","roots":3}`

**Cost and memory** Use the full orbital and electron counts in the CI formula above. The implementation also budgets dense singlet transforms. Read estimatedArrayMiB and determinantProducts before expanding the model.

**Inspect** `determinantProducts`, `estimatedArrayMiB`, `groundResidualHa`, `residualHa`, `nuclei[].purity`, `states[].excitationEV`

**Next check** Enlarge electronic and nuclear bases independently while tracking the same state. For an unaffordable full space, calibrate a NEO-CASCI reduction on the smaller case before transferring it.

### NEO-CASCI

**Use** Compare coupled singlet states or test which electronic orbitals matter using fixed NEO-HF orbitals and a full nuclear basis.

**Reasons to reconsider** Large orbital relaxation is expected or the important orbitals fall outside the contiguous active window. The molecular NEO route does not take an arbitrary orbital list.

**First calculation** Inspect activeIndices for a 2-electron, 2-orbital frontier pair. Use roots=3 for a first scan when dimension permits. Extend to 4 electrons in 4 orbitals only if both counts fit.

**Template options** `{"method":"rhf","basis":"3-21g","activeElectrons":2,"activeOrbitals":2,"roots":3}`

**Cost and memory** Use active counts in the CI formula. Inactive electrons reduce the CI size, but full AO transformations still require memory proportional to n⁴.

**Inspect** `activeIndices`, `activeNaturalOccupations`, `estimatedArrayMiB`, `residualHa`, `states[].excitationEV`

**Next check** Widen the window and compare the observable. With one site use NEO-CASSCF for ground-state relaxation. Compare to NEO-FCI where the full problem fits.

### NEO-CASSCF

**Use** Relax electronic orbitals when a single quantum H/D site couples strongly to a nearly degenerate ground-state orbital pair.

**Reasons to reconsider** The target requires several quantum sites, excited-state averaging or transition properties. A stationary local orbital solution may miss another minimum.

**First calculation** Use the same activeElectrons and activeOrbitals as a one-site NEO-CASCI check. Pick a basis with inactive or external orbitals to allow orbital relaxation. Omit roots.

**Template options** `{"method":"rhf","basis":"3-21g","activeElectrons":2,"activeOrbitals":2}`

**Cost and memory** CI solves repeat during orbital optimization. The preflight adds orbital derivative arrays and terms proportional to n⁴ and to activeOrbitals² × singletCount². Check ciDimension and orbitalRotations.

**Inspect** `initialCIHa`, `energyHa`, `orbitalRotations`, `orbitalGradientNorm`, `residualHa`, `activeNaturalOccupations`

**Next check** Test a larger active window and basis. Compare NEO-FCI on a tractable model. With zero orbital rotations the example tests CI only.

### NEO-MP2

**Use** Estimate second-order energy corrections and separate electron–electron, electron–nuclear and nuclear–nuclear contributions.

**Reasons to reconsider** The reference has near-degenerate orbitals, or a correlated proton density is needed. Nuclear profiles remain at NEO-HF. Inspect the gap warning below 0.01 Ha.

**First calculation** Use one well-separated single-reference geometry. Compare to NEO-HF with identical sites and basis. Include two sites to examine a nuclear pair term.

**Template options** `{"method":"rhf","basis":"sto-3g"}`

**Cost and memory** One perturbative correction after NEO-HF. The preflight adds two n⁴ arrays to the mixed blocks. A larger virtual space increases the work of transforming integrals.

**Inspect** `mp2.terms`, `mp2.minGapHa`, `correlationHa`, `densityMethod`

**Next check** For a well-separated reference, compare NEO-CCSD. For small gaps, vary a NEO-CASCI active space and inspect occupations before interpreting MP2.

### NEO-CCSD

**Use** Test whether iterating single and double excitations changes a small, single-reference energy difference relative to NEO-MP2.

**Reasons to reconsider** Strong static correlation dominates or the desired output is a correlated nuclear density. The reported profiles use NEO-HF.

**First calculation** Start from a checked MP2 reference with no ccVirtuals cap. If truncation is essential, increase electronic and nuclear caps separately and keep them matched across structures.

**Template options** `{"method":"rhf","basis":"sto-3g"}`

**Cost and memory** Iterative amplitudes in the combined orbital space. The CC preflight checks seven M⁴ FP64 arrays in addition to a separate full-space check. The uncapped MP2 step still runs.

**Inspect** `ccsdCorrelationHa`, `singlesNorm`, `doublesNorm`, `forbiddenAmplitudeNorm`, `truncatedVirtuals`, `discardedMP2Ha`

**Next check** Converge virtual caps before comparing NEO-CCSD(T). A discarded MP2 term is a diagnostic and cannot establish a bound on the omitted CC correction.

### NEO-CCSD(T)

**Use** Quantify the perturbative triples increment on a few small, stable single-reference structures or isotopologues.

**Reasons to reconsider** The reference is multiconfigurational, triples are comparable to the target difference or the aim is a triples-corrected nuclear density.

**First calculation** Match the converged CCSD basis, quantum sites and retainedVirtuals. Compute the differential triples contribution for both members of a pair. Keep the signed increment.

**Template options** `{"method":"rhf","basis":"sto-3g"}`

**Cost and memory** Carries the CCSD integral and amplitude storage plus triples work. The same CC guard applies. Leave headroom for temporary buffers and time one representative structure first.

**Inspect** `triplesHa`, `ccsdCorrelationHa`, `retainedVirtuals`, `forbiddenAmplitudeNorm`, `densityMethod`

**Next check** Check basis and virtual-space convergence again. Benchmark against NEO-FCI in a common smaller basis. For a suspect reference inspect NEO-CASSCF occupations on a one-site model.

## Study dispatch

Use these exact kind values inside spec. Each cited example is in the source tree. METHODS.json embeds a template when available.

### materials (35)

- abinitioSOC — Evaluate spin-orbit effects. Check the Hamiltonian, spin state and basis. See examples/soc-crystal.json.
- atomPimd — Sample a ring polymer. Converge bead count, time step, equilibration and the force model. See examples/atom-pimd.json.
- comparisonBenchmark — Join classical or quantum results to unit- and condition-matched observations. Check coverage, exclusions, uncertainty, time and costs before interpreting any advantage. Example with three diatomics in examples/comparison-benchmark.json. See examples/comparison-benchmark.json.
- crystalSymmetry — Classify a cell and reduce sampling. Check the symmetry tolerance and site labels. See examples/crystal-symmetry.json.
- dmrg — Resolve a finite active-space or lattice model. Vary bond dimension and inspect discarded weight. See examples/dmrg.json.
- gapResponse — Track the gap along displacements. Check band identity, step size and fitting range. See examples/gap-response-lih.json.
- gfn2Xtb — Native libxtb GFN2-xTB molecular energy and analytic gradient. Set task=batch or hessian for paired displacements. Use verify=all to check all restarts. See docs/gfn2-xtb.md. See examples/gfn2-xtb.json.
- hubbardRing — Solve a half-filled model ring. Check finite size and the reference sector. See examples/hubbard-ring.json.
- iceRules — Generate ice structures. Validate hydrogen bonds and ordering before computing energies. See examples/ice-rules.json.
- instanton — Minimize imaginary-time action. Check path, discretization and prefactor assumptions before interpreting a splitting. See examples/instanton.json.
- instantonSampling — Prioritize new energy samples. Verify the surrogate and the action on held-out points. See examples/instanton-sampling.json.
- isotopeSweep — Enumerate substitutions. Preserve atom mapping and test equivalence claims. See examples/isotope-sweep.json.
- latticeResponse — Study phonons or scattering. Verify sampling, acoustic modes and model assumptions. See examples/lattice-lid.json.
- localNEO — Select a local quantum region or calculate an embedded cluster. Test boundary and radius effects. See examples/local-neo.json.
- materialResponse — Infer response from supplied samples. Verify task, strain convention and units. See examples/material-response.json.
- methodComparison — Run RHF, MP2 and CCSD, then compare singlet CASCI, VQE and SQD on identical active integrals. Check reference scope, convergence, active-space changes and shared preparation time. No device submission. See examples/method-comparison.json. See examples/method-comparison.json.
- mlpSearch — Search candidate structures with a potential. Recheck low-energy structures independently. See examples/mlp-search.json.
- mp2Derivatives — Differentiate relaxed RHF-MP2 gradients. Inspect step sensitivity, asymmetry and the energy check. See examples/mp2-derivatives.json.
- nuclearPath — Quantize nuclear motion on a path. Test mass metric, domain and grid sensitivity. See examples/nuclear-path.json.
- observableStudy — Allocate calculations against an observable tolerance. Validate held-out errors and state labels. See examples/observable-study.json.
- opticalBulk — Evaluate optical spectra. Converge k points, states and broadening. See examples/optical-bulk.json.
- overlapCI — Estimate pair increments from overlapping atom blocks. Use an explicit partition, check full FCI on small molecules or neutral Gamma cells and vary the graph. See examples/overlap-ci.json.
- periodicNEO — Solve periodic electron and quantum-nucleus densities together. Compare clamped, H and D results and vary basis, cell and mesh. See examples/periodic-neo.json.
- phaseDiagram — Compare phases and voltages. Use a common energy reference and complete competing phases. See examples/phase-diagram.json.
- porous — Estimate pore and adsorption observables. Check probe radii, force field and external input status. See examples/porous.json.
- quantumConformers — Generate and deduplicate conformers, refine with DFT and re-rank with paired H/D NEO-HF. Test sensitivity to the proposal pool, sites and basis. Trial WKB rates require an attempt frequency. See examples/quantum-conformers.json.
- quantumObservation — Run competing photoreaction channels or explicit coupled wavepackets. Validate model provenance, integration error, detector response and true holdout conditions separately. Use the local simulator for counting. No remote submission through the Study API. See examples/quantum-observation.json.
- salmon — Prepare SALMON input or parse supplied output. This Study route does not launch a SALMON job. See examples/salmon.json.
- solidProperties — Analyze solid-state data. Check task-specific approximations and input provenance. See examples/solid-topology.json.
- symmetricScan — Scan an inversion-symmetric H₂ model. Check state and symmetry before reuse. See examples/symmetric-scan.json.
- targetGrid — Select costly points for a minimum or gap. Hold out independent points and check missed extrema. See examples/target-gap.json.
- transferRoutes — Compare candidate transfer paths. Search multiple starts before assigning a mechanism. See examples/transfer-routes.json.
- tunnelDynamics — Compare environmental rate models. Separate the splitting in Hz from transition rates per second. See examples/tunnel-dynamics.json.
- vibronic — Estimate gap changes from vibrations. Check forces, frequencies and displacement sizes. See examples/vibronic.json.
- wannierEph — Evaluate displacement response in a Wannier representation. Verify basis alignment. See examples/wannier-eph.json.

### molecular (19)

- pyscf — Run a molecular electronic-structure job. Check method/task compatibility and convergence. See tools/ai-catalog.mjs.
- orca — Operator-installed ORCA with an explicit local binary. Single points or RHF harmonic frequencies. See tools/ai-catalog.mjs.
- psi4 — Operator-configured Psi4 interpreter. Single points or RHF frequencies from differences of gradients. See tools/ai-catalog.mjs.
- IR — Predict harmonic vibrations. Check the stationary point and imaginary frequencies. See tools/ai-catalog.mjs.
- NMR — Calculate shielding tensors. Use a consistent chemical shift reference. See tools/ai-catalog.mjs.
- NEO-HF — Map a ground-state H/D density or screen which hydrogen bonds deserve a correlated calculation. See tools/ai-catalog.mjs.
- NEO-DFT — Test whether a local electron–proton correlation (EPC) functional changes proton localization or a ground-state energy difference. See tools/ai-catalog.mjs.
- NEO-TDDFT — Assign vertical singlet excitations and distinguish a low nuclear mode from a bright electronic transition. See tools/ai-catalog.mjs.
- NEO-FCI — Obtain a small finite-basis singlet reference for a correlated nuclear density, a correlation energy or a set of low states. See tools/ai-catalog.mjs.
- NEO-CASCI — Compare coupled singlet states or test which electronic orbitals matter using fixed NEO-HF orbitals and a full nuclear basis. See tools/ai-catalog.mjs.
- NEO-CASSCF — Relax electronic orbitals when a single quantum H/D site couples strongly to a nearly degenerate ground-state orbital pair. See tools/ai-catalog.mjs.
- NEO-MP2 — Estimate second-order energy corrections and separate electron–electron, electron–nuclear and nuclear–nuclear contributions. See tools/ai-catalog.mjs.
- NEO-CCSD — Test whether iterating single and double excitations changes a small, single-reference energy difference relative to NEO-MP2. See tools/ai-catalog.mjs.
- NEO-CCSD(T) — Quantify the perturbative triples increment on a few small, stable single-reference structures or isotopologues. See tools/ai-catalog.mjs.
- TDA — Evaluate vertical excitations. Track roots across geometries. See tools/ai-catalog.mjs.
- DeltaSCF — Follow a target electronic configuration. Check occupancies and root stability. See tools/ai-catalog.mjs.
- predictiveSCF — Predict starting densities between structures. Recheck the final state and residual independently. See examples/predictive-scf.json.
- selectedCI — Perform selected CI. Tighten thresholds and check stochastic errors. See examples/selected-ci.json.
- activeSpace — Screen active spaces and verify orbital continuity. See examples/active-space.json.

### other (7)

- isolatedSkill — Reviewed script in Linux namespaces. Supply a pinned archive and typed voltage inputs or completed ORCA output. See examples/voltage.json.
- ISOTOPE — Compare harmonic isotope shifts. Verify mode assignments and geometry. See tools/ai-catalog.mjs.
- neoPair — Newly registered method. Check the implementation and validate independently.
- PCET — Estimate rates and isotope effects. Document coupling, reorganization energy, driving force and level convergence. See examples/pcet-anharmonic.json.
- bands — Calculate a sampled band gap. Check k mesh, band edges and gap definition. See examples/bands-mixture.json.
- sqd — Estimate a selected-space energy by local sampling. Check sector, seed and retained weight. See tools/ai-catalog.mjs.
- vqe — Simulate a variational energy. Separate ideal values from finite-shot samples. See tools/ai-catalog.mjs.

## Discovery

Standard MCP tools
aether_formula, aether_sheet, aether_study, aether_migrate, aether_materials, aether_protein, aether_diagnose, aether_sqd, aether_photo, aether_md, aether_screen, aether_qpe, aether_pcet, aether_reference, aether_samples, aether_calculate, aether_dynamics, aether_properties, aether_build, aether_batch, aether_project, aether_vqe, aether_slurm, aether_parse, aether_convert

Paired project operations
searchJobs, planIteration, startIteration, iteration, stopIteration, interpret, getPlan, setPlan, basisSearch, basisFetch, quantumStudy, cancelNeoScan, quantumReports, theorySpectrum, spectrumReports, accuracy, accuracyReports, getView, setView, verifyArchive, packageList, packageLimits, packageMethods, packageCalculate, packageRun, inspect, preflight, submit, snapshot, note, search, validate, compare, workflow, resume, retryFailed, revise, export, budget, blindCase, review, reviews, propose, sketch, dispatch, adaptive, figure, list, result, log, tail, stop, retry, recover, restart-gbw, restart-checkpoint, enqueue

Study MCP tools
aether_compare_isotopes, aether_timing, aether_budget, aether_preflight, aether_skills, aether_solve, aether_observable, aether_reparse, aether_crosscheck, aether_reference, aether_workflow, aether_capabilities, aether_studies, aether_crystal, aether_plan, aether_note, aether_estimate, aether_run, aether_sweep, aether_monitor, aether_record, aether_resume, aether_recover, aether_recover_scf, aether_validate, aether_converge, aether_compare, aether_figure, aether_cite, aether_manuscript, aether_supporting_info, aether_audit, aether_reproduce

CAPABILITIES.json contains the per-tool schemas and Python signatures. METHOD names and job kinds have different scopes. Use aether_pcet on the standard server or PCET in a Study job. Use aether_crystal on the Study server for supported cell generators. For a DMRG solver or SALMON output, check which operations are local and which need an independent executable.
