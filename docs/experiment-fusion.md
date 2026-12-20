# Combine measurements to screen structures

## Choose an entry point

In Results → Experimental spectra, load measurements from the same sample. The original overlay and position score still follow the active scan. Combined evidence evaluates all enabled scans together. Select Compare all to score existing candidates without running new calculations. Predict & compare starts calculations. It accepts up to eight candidates or, with an empty candidate list, a supported formula or SMILES. For an unknown MS sample, identify the monoisotopic precursor, check the ion and tolerance and leave the formula field blank. The generator only proposes formulas that have matching local structure templates. The list is not exhaustive. Review protonation, charge, multiplicity, connectivity and sample purity.

Example with synthetic input

1. Choose MS, Peak list, then paste 47.04914,100 as a measurement. Select that peak and choose [M + H]⁺ at 5 ppm.
2. Select Predict & compare. Ethanol and dimethyl ether have the same formula and matching nominal isotope centroids. The MS result is indistinguishable. Even if the two electronic energies differ, neither energy identifies the unknown sample.
3. Check the proposed ¹³C NMR follow-up. The two connectivity graphs have two versus one distinct carbon environments. Graph equivalence alone cannot predict observed resolution or absolute shifts.
4. Add independently measured IR, NMR or other spectra and their candidate predictions. Under Screening options set a weight or axis offset for the selected measurement. Weight zero excludes a scan. Set channel-specific combined uncertainties under Screening options and Reference, uncertainty & scaling. The same offset is not automatically applied to other measurements.
5. Select Compare all. Select a row and inspect its conflicting peaks. Select a conflict to return to the corresponding overlay. Inspect unassigned peaks, alternatives, sigma-normalized residuals and the effect of missing data. Save the evidence JSON before closing the tab. It includes coordinates and experimental traces.

## Input and prediction coverage

Use a calibrated x column and an intensity column. Use F2 ppm, F1 ppm, intensity triples for 2D NMR. Choose Peak list for stick data and Profile for continuous traces. Inspect inferred axes before comparing. Unit conversion is the user's responsibility for plain tables.

- IR · Positive wavenumbers in cm⁻¹. Web RHF/STO-3G finite-difference optimization and modes up to 12 atoms, or an enabled Desktop PySCF route. Check stationary geometry, excluded modes and frequency scaling.
- 1H and 13C · Separate NMR channels in ppm. Set the correct nucleus for each scan. Supply reference shieldings at the same theory level as the calculated shieldings. Desktop RHF/GIAO or imported results. No J splitting or automatic solvent correction.
- COSY, NOESY, HSQC and HMBC · Observed cross-peaks compared with structural hypotheses from chemical shifts, connectivity and distance. F2 is proton, F1 is carbon for the heteronuclear modes. No transfer intensities are simulated.
- RAMAN · Shift in cm⁻¹. Import a calculated Aether response result from the Raman runner or supply candidate reference lines.
- UVVIS · Absorption wavelengths in nm. Local vertical singlet CIS or a supplied spectrum. For Aether TDA and CIS files the importer filters dark transitions, preserving predicted line positions and oscillator strengths.
- FL · Fluorescence wavelengths in nm. Choose Desktop for a tracked first-root singlet TDA vertical emission estimate with up to 15 relaxation steps. For an existing Aether TDA file select Fluorescence before importing. Requires a converged emission energy. No vibronic envelope, quantum yield or emission from an absorption maximum is inferred.
- MS · Positive m/z and errors in ppm. Check adducts, charge and isotope composition. The built-in prediction uses nominal isotope centroids, not fragmentation.
- XRD · Powder diffraction 2θ in degrees from 0 to 180. Supply references or predictions for actual crystal phases measured or calculated with the same wavelength. An isolated molecule does not specify a crystal structure. This workflow performs no crystal solution or Rietveld refinement.

To supply a reference, load it with Load reference trace or paste it using Reference. Select that reference and its matching candidate under Screening options, then choose Attach reference. Verify trace identity and axis units before use. An attached reference takes precedence for its channel. Use Clear reference on the corresponding active scan and candidate to remove that assignment. Imported Raman, CIS and TDA result files become reference traces for explicit assignment. Avoid using the unknown measurement itself as a reference.

## Local automation

The offline JavaScript API can run from the extracted Kit. This is a local Node module entry point, not an MCP operation. The following code runs from the Kit root in a CommonJS script.

```js
for (const name of ['model','chem','builder','formula','excited','dynamics','pathways','ensemble','experiments']) {
  require('./src/' + name + '.js')
}
const E = globalThis.Experiments
async function study() {
  const signals = [E.parse('47.04914,100', {kind:'MS', sticks:true})]
  const result = await E.screen({
    signals, mz:47.04914,
    options:{shared:{adduct:'H',ppm:5}},
    progress:({name,task})=>console.log(name,task)
  })
  console.log(result.analysis.status, result.analysis.next, result.failures)
  for (const m of result.models) console.log(m.name, m.search, m.energyHa)
}
study().catch(console.error)
```

The optional predict(model, task) callback can route geometry, IR, NMR, UVVIS or FL to an approved local calculator. Return atom coordinates in the original order and units. Keep geometry fixed after the IR step. No callback is necessary for the built-in Node torsion, IR and CIS paths. Missing Desktop-only paths are recorded as failures. Inspect result.failures even if a ranking was produced. Use cancelled to stop before another task. The Web UI runs its chemistry in a worker. Fresh candidates use six seeded torsion trials when eligible and otherwise one RHF single point. The lowest sampled structure is a starting guess, not a thermally averaged ensemble or proof of a global minimum. Existing computed geometries with modes, shieldings, optical data or prior search records are preserved. For a fresh search supply a fresh structure. Rerunning with new theory requires replacing prior calculations.

For a comparison using supplied peaks, continue in the same script with the following independent synthetic example. It exercises multiple channels and deliberately leaves the Raman predictions available for planning.

```js
const signals = [
  E.parse('1110,100', {kind:'IR', sticks:true}),
  E.parse('40,1', {kind:'NMR', element:'C', sticks:true})
]
const models = E.structures('C2H6O')
const lines = (unit, x) => ({unit, method:'synthetic fixture', peaks:[{x,y:1}]})
models[0].spectra = {IR:lines('cm⁻¹',1110), '13C':lines('ppm',40), RAMAN:lines('cm⁻¹',510)}
models[1].spectra = {IR:lines('cm⁻¹',1500), '13C':lines('ppm',22), RAMAN:lines('cm⁻¹',800)}
const options = {channels:{IR:{sigma:20}, '13C':{sigma:2}}, scans:[{weight:1},{weight:1}]}
const report = E.fuse(signals,models,options)
console.log(report.status,report.worstGap,report.rows,report.next)
```

Use keys IR, 1H, 13C, COSY, HSQC, HMBC, NOESY, RAMAN, UVVIS, FL, MS and XRD in model.spectra and options.channels. For two-dimensional peaks add x2 to each entry. XRD requires unit "° 2θ". To import a complete candidate in the GUI add format "aether.candidate.v1", name, atoms, charge, multiplicity and spectra. For calculated NMR use options.shared.references.H and .C for the two reference shieldings. Settings in options.scans override the corresponding channel settings, which override shared values. Replay an exported aether.evidence.v1 object with E.fuse(data.signals, data.models, data.options) in the same version.

## Interpret the evidence

Up to 12 measured spectra and 24 candidates can be scored. The rank includes a measurement only when every candidate has a usable prediction. Missing values are reported separately. Replicate scans divide their weight by their channel's repeat count. Default weight is one per channel. Inspect common coverage and all missing entries before reporting a result.

The position score uses one-to-one assignments within 3σ, Gaussian weights and a count normalization. One-dimensional matching preserves order, while the two-dimensional procedure is greedy. Up to 256 observed and 512 one-dimensional predicted peaks are considered per scan. For 2D, up to 5000 predicted cross-peaks are considered. Unassigned observed peaks and matches beyond 2σ are flagged as conflicts. The JSON includes predicted lines without measured assignments for 1D. A conflict can reflect calibration, impurities, noise, line selection or model limitations.

The nominal score is accompanied by scores at 75% and 125% of the specified uncertainties. The conservative gap compares the leader's narrower-width score to the largest broader-width rival score. Leave-one-channel-out checks report reversals. The 60-point minimum and five-point separation rule are screening heuristics. The score and width range are neither a posterior probability nor a confidence interval. No automatic identification is claimed. Missing evidence, no common prediction, a single candidate, weak fits, ties and sensitivity to omitted channels have separate statuses.

Among unmeasured channels with predictions for the leading pair, the recommendation ranks disagreement by 100 minus the larger of the two directional scores using broadened uncertainties. When direct predictions are unavailable it may suggest ¹³C or ¹H NMR from different counts of graph environments. That fallback is explicitly marked as a heuristic. A missing recommendation means there was insufficient evidence for an actionable contrast. Review sample conditions, confounding and measurement feasibility separately.

