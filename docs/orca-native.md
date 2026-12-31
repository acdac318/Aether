# Reviewing and running ORCA inputs in Aether

Run checkout commands from `source/` unless specified otherwise.

Use this route for a reviewed local ORCA input that must retain its original physics and numerical controls. ORCA must be installed and appropriately licensed by the operator. Aether distributes no ORCA binary or third-party basis library. The browser can inspect and re-export a validated original. Only the local operator CLI here can start a native run.

## Audit first

Run from the Aether source directory. The commands below read existing files in place. Use an offline, non-synchronized working directory for any private outputs. Aether's normal editable migration form remains a separate, limited converter.

```sh
node bridge/orca-native.cjs inspect case.inp
node bridge/orca-native.cjs review case.inp
node bridge/orca-native.cjs compare direct/case.inp managed/case.inp
node bridge/orca-native.cjs modes case.hess reference.hess
node bridge/orca-native.cjs endpoints forward.xyz backward.xyz reactant.xyz product.xyz 0.001
python -I -B tools/orca_audit.py --pyscf first.inp second.inp
```

The endpoint tolerance in the example is an illustrative pair-distance tolerance in Å. Choose it in the scientific protocol. A review looks for adjacent files with the same stem and extensions `.out`, `.engrad` and `.xyz`. A standalone Hessian can be checked even after an interrupted optimization. Audit output is JSON, one line per input in the Python tool. It never starts a calculation. Code 2 marks missing or inconsistent evidence. A file or syntax error gives code 3 in the Python audit, code 1 in the native CLI. Do not redirect private diagnostics into a public or synchronized folder.

## Compatibility and method choice

| Control | Native input and output evidence | Independent PySCF path |
|---|---|---|
| Geometry and identity | One Cartesian Å block, literal order, H–Kr, charge, parity and multiplicity checks. Input round trip retains comments and whitespace. Output echo compared after whitespace and comment normalization. | Same order, electron counts and atom-specific orbital assignment. No ECP translation. |
| Basis | Selected Pople, correlation-consistent and def2 names, including 6-31+G*, ma-def2-TZVP, def2-TZVPD. Element and site NewGTO, explicit contractions, and selected auxiliary overrides. Report spherical and Cartesian counts and small-overlap removals where printed. | Check local tables, AO count by site, contracted shell fingerprint and smallest overlap eigenvalue. No silent substitute or AO deletion. Matching dimensions alone cannot certify identical libraries. |
| Contractions | Compare S through I exponents and coefficients within half the final printed decimal plus conversion roundoff. Where the table is normalized, independently compute the norm of the specified contraction from normalized primitive overlaps. Report raw and compared coefficient differences separately. | Build shells from the original numbers. Internal normalization, name equivalence, site-specific tables without site labels and auxiliary bases need extra evidence. |
| XC and dispersion | Preserve PBE0 and explicit LibXC BHandH, RKS/UKS, D3BJ, RIJCOSX, def2/J, NoRI, DefGrid3 and TRAH. | Query the local LibXC ID and hybrid fraction. Never conflate BHandH and BHandHLYP. Matching library metadata cannot establish equality of grids, exchange, dispersion or SCF. |
| Environment | Preserve selected SMD or CPCM solvent names, permittivity, refractive index, solvent radius, supported surface choices, Lebedev count and H/non-H thresholds. | No exchange of SMD and CPCM. Unsupported radii or surface syntax stop the native parser as well. |
| Initial state | MORead with a local GBW, PModel, NoAutoStart, selected guesses and explicit SCF controls. Check file name, read marker and digest of supplied bytes. | Requires Native for seeded or stability-controlled work. No inference from the final energy alone. |
| SCF and stability | Record printed convergence history, residuals, tolerance, occupation blocks, spin excess, stability verdicts, printed roots or Davidson scope. Distinguish a single printed lowest eigenvalue from a printed spectrum. | The small independent calculation is singlet RHF, gas-phase SP or EnGrad with explicit residual checks. No automatic replacement for an unrestricted solution. |
| Geometry and reaction paths | EnGrad, NumGrad, Opt, OptTS, Freq, NumFreq, selected constraints, Hessian, IRC options passed through. Inspect evaluated and proposed geometries separately. | No automatic TS, solvent, IRC or frequency migration. |
| Resource choices | Check requested processes, explicit per-process memory, free staging space and trusted installed version. | Explicit resource or unsupported controls block conversion. A successful basis-only audit never activates a new engine. |

`src/orca-native.js` is the syntax allowlist. It rejects unknown blocks, conflicting flags, compound jobs, arbitrary commands, remote paths and indirect geometry reads. Use `OrcaLab.parseNative` or `Migration.inspectNative` for the source-preserving path. The legacy editable `OrcaLab.parse` and `Migration.map().spec` do not grant native execution rights. The Migration panel exposes a reviewed download, with stale saves disabled. Input is limited to 1 MiB. Output inspection currently reads up to 128 MiB of text, 32 MiB per gradient/XYZ file and 64 MiB per Hessian.

## Local execution and reuse

Use only authorized, disposable test inputs with the following commands. Choose existing input and private store directories with independent paths. Ensure that scratch capacity covers the method's actual requirements. A 512 MiB staging margin alone does not ensure adequate scratch space. The version, one-core limit and memory below are examples.

```sh
node bridge/orca-native.cjs run inputs/demo.inp --exe /opt/orca/orca --version 7.0.0 --max-cores 1 --memory-mb 512 --store /private/runs --confirm
node bridge/orca-native.cjs series inputs/a.inp inputs/b.inp --exe /opt/orca/orca --version 7.0.0 --max-cores 1 --memory-mb 512 --store /private/runs --confirm
```

Add `--sidecar seed.gbw=SHA256` for each required file, replacing SHA256 with the 64 hexadecimal characters from a trusted prior manifest. This also works with `review` and `compare`. Both directories of a seeded comparison must contain the pinned file. An output message cannot recover the missing identity of a historical seed. Treat an independently supplied digest as trustworthy only when its origin is known.

The CLI uses a private working directory per hash of exact deck bytes, main executable digest, version and companion hashes. It calls the selected program directly without a shell. A fresh directory prevents accidental AutoStart from a prior result. Startup tries the existing version probe. Versions that do not identify themselves must not be forced through. A process caches executable identity while the file stamp stays unchanged. Keep the installed ORCA helpers, MPI environment and linked libraries immutable, and use a new store when those change. This assumes an operator-controlled installation and store. It does not attest to every helper binary or defend against an adversary rewriting the ledger.

Series runs sequentially, preflights the whole list, checks identities and resources again per input and stops at the first failed gate. Inputs must share the same authorization and sidecar policy. The output is one JSON result per completed item. A prior accepted run is read back only after an integrity check and a new result review. Uncertain submissions, modified artifacts, failures and partial receipts remain in place. Never recover by overwriting a run. Investigate the cause and explicitly select a fresh location for an authorized retry.

## Interpreting evidence

1. A verified output establishes only the requested program checks. Normal termination, SCF convergence, a stable tested subspace, a converged geometry and the intended electronic state are distinct findings. Inspect residuals and their printed tolerances, especially when the program uses a composite stopping rule. An intermediate Hessian or a proposed XYZ after an optimization limit cannot certify a minimum or transition state.
2. Fixed-geometry comparisons require identical input hashes and program versions, electronic identity, AO count, compatible stability and initial-state evidence. Maximum differences are 1e-6 Eh in total energy, 1e-5 Eh/bohr per gradient component and 1e-7 Å per coordinate. The stricter application gate also needs matched electronic states and independently converged density integrals. Never use same-file self-comparison as replication.
3. For a proposed alternative engine, first match operators and states. Record absolute offsets and relative energies separately. A reaction difference of at most 0.1 kcal/mol is an initial criterion only. Resolve smaller splittings more tightly and check ordering before selecting an engine.
4. Compare occupation and spin, occupied subspaces, regional density differences, absolute spatial differences, independent forces and stability across seeds in both directions. A null target-state verdict calls for independent review. No automatic stability eigenvector extraction from proprietary restart files is implemented.
5. Confirm terminal gradients and curvature independently. Mode comparisons require the same atom sequence, isotope masses and Cartesian frame. Near-degenerate modes require subspace review. Verify the imaginary displacement along the intended reaction coordinate and both IRC connections to independently verified endpoints. Automatic TS and IRC approvals remain disabled.

See [independent calculations and density integration](orca-accelerated.md), [site controller](orca-controller.md) and [resource planning](orca-planning.md).
