# Local calculations and independent checks

Use the matching source checkout or development wheel. Work in a local directory. Commercial solvers and third-party scripts are not packaged. Ensure your use of installed software is licensed. No cloud account or remote machine is required.

## Nuclear quantum research

Use [the goal-based guide](./nuclear-research.md) for proton motion, isotope pairs, light and open systems. The same Study record is available from Python, CLI and MCP.

## Single points

Set AETHER_ORCA_BIN to an absolute path to the installed ORCA executable. Windows can instead set AETHER_ORCA_WSL to the absolute Linux path in the default WSL distribution. For Psi4, set AETHER_PSI4 to its Python executable in an environment with Psi4 installed. Set AETHER_ORCA_BUILD and AETHER_PSI4_BUILD to environment identifiers when changing libraries or basis files. Restart the server after changing a configuration. Solver binaries must be trusted by the operator. They are not run inside the skill sandbox.

    python tools/research.py crosscheck examples/crosscheck-water.json
    python tools/research.py crosscheck examples/crosscheck-water.json --max-new 3
    python tools/research.py reparse ORCA_JOB_ID --max-new 1

Use the same --root and --title for all calls. A smaller budget pauses between jobs. Use Study.crosscheck(spec, max_new=3) or MCP aether_crosscheck with study, spec and maxNew. Retrieve one record by id with aether_record. Use Study.reparse(id, max_new=1) or aether_reparse to compare two readers. Inspect consistent and each check even when the job is complete. This compares parsing of the same printed numbers.

Crosscheck accepts two or three of pyscf, orca and psi4, RHF or UHF, sto-3g, 3-21g or 6-31g, sites H through Ar and Cartesian coordinates in angstrom. Compare electronic plus nuclear total energies in Ha. The declared tolerance applies to the largest pairwise difference. The example 1e-8 Ha tests numerical consistency for small HF jobs. Internal thresholds and initial guesses differ. Inspect occupations and spin before comparing open shells. This test does not assess experimental accuracy.

For a single calculation use Study.run(spec), MCP aether_run or python tools/research.py local INPUT.json --max-new 1. The ORCA and Psi4 skill examples use a fixed water geometry. Other optional routes include restricted MP2 single points (check frozen-core conventions), cc-pvdz and def2-svp. RHF task freq uses ORCA Freq or Psi4 finite differences of analytic gradients. Check stationarity first. A single harmonic curvature is not a measured fundamental. Jobs use one CPU thread with a default solver memory request of 1024 MB, plus runtime overhead. Set maxSeconds and the Study timeout to match the available local budget. Cost depends strongly on the orbital basis. Use a small pilot and review wallSeconds.

## Reviewed offline analysis

The operator previews the manifest first. Staging fetches two fixed files and the MIT license from the [pinned upstream tree](https://github.com/learningmatter-mit/AtomisticSkills/tree/5a870a583c179d9b9ee843e7cbde116a6110b4c7), copyright 2026 Bowen Deng. An existing git archive at that commit also works as the first argument. Hashes refer to the reviewed CRLF representation. No arbitrary repositories, package installers or shell arguments are accepted.

    python tools/reviewed_skills.py
    python tools/reviewed_skills.py https://github.com/learningmatter-mit/AtomisticSkills --stage ./reviewed

Set AETHER_SKILL_ARCHIVE to the returned absolute zip path in the local server environment. Removing the variable disables new executions. Previously recorded results remain accessible. To replace a bundle, review the new source and update the policy pins first. A mismatched pin fails closed. The installed Linux or WSL host needs distro Python, bubblewrap with user namespaces enabled, and libseccomp.so.2. Test with python3 -I -B tests/local_research_test.py inside Linux. Unsupported hosts must not bypass isolation. Workers see restricted read-only system libraries, no project or home directory, and no inherited account environment. The limits are 3 CPU seconds, 8 seconds elapsed inside the launcher, 192 MiB address space and 1 MiB combined output. This is a narrow allowlist for two reviewed scripts, not an execution service for arbitrary code.

    python tools/research.py local examples/voltage.json --max-new 1

The [LiFePO4 example](https://github.com/learningmatter-mit/AtomisticSkills/tree/5a870a583c179d9b9ee843e7cbde116a6110b4c7/skills/mat-intercalation-voltage/examples/LiFePO4) contains MACE-MH-1 endpoint energies. Voltage equals (E_empty + n E_metal / N_metal − E_full) / (n z) in volts for total energies in eV, n inserted ions and z electrons per ion. Match cell contents and energy references. The result is a model average, not a measured discharge curve. No model weights are required. The other approved job takes skill orca-output and input.text containing one completed, converged ORCA log up to 512 KiB. See the recorded source, script SHA-256, license and input for attribution.

## Verify a number

Call Study.observable(job_id, {"goal":"frontier orbital gap","unit":"eV"}) or aether_observable with study, id and spec. For CLI use python tools/research.py observable REQUEST.json with id and spec in the file. Include action and an exact unrounded value to verify a proposed statement. A withheld result means stop and review the source. Supported goal keywords cover total energy, frontier orbital gap, insertion voltage, dipole moment and vibrational wavenumbers. Choose a zero-based modeIndex for a polyatomic spectrum. For diatomic stretching requests the highest positive mode is selected unless significant imaginary modes are present. This is a conservative keyword and data check, not natural-language proof or an assignment of normal modes.

## Reproduction

Keep the versioned inputs, job IDs, output digests, tool versions and the declared error threshold. Record whether results were reused. Re-run in a new study directory to force independent computation. Report the geometry, basis, electronic state and convergence tests together. Never infer a physical error bound from agreement between two readers.
