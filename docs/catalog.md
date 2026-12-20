# Calculation database and exact reuse

Home → Calculation database lists 1,098 bundled energy calculations. Search for terms such as `H2 MP2 0.74`. Expand a molecule and use the JSON button on any calculation to inspect its Cartesian geometry, solver fingerprint, SHA-256 digest, convergence settings, energy, iteration count and independent difference. Save JSON exports all matching rows across pages. The database never uploads a structure.

## Browse by molecule

Open a molecule to browse its calculations. Type any combination of name, chemical formula, method, basis, diatomic distance, or source in the search box. Select a calculation to update the structure preview and inspect its exact values. Use Reset to remove any imported collections from this tab.

The cards group results for browsing. Check the atom coordinates and settings before reusing a result. Different isomers, electronic states, isotope assignments or settings are not interchangeable. A preview does not grant permission to reuse a calculation or add it to training data. See [contributing a dataset](calculation-database.md) for the JSON format and how to list a file hosted in your own GitHub repository.

## Native reference table

Atom 1 is at the origin and atom 2 is H on the positive x axis in Å. For H₂ (101 distances), LiH (51) and HF (31), two methods (restricted HF and all-electron MP2) and three bases (STO-3G, 3-21G and 6-31G) give 183 × 6 = 1,098 cases. They are three diatomic systems, not a chemistry-wide benchmark. Most of the geometries are off equilibrium. A converged solution need not be stable or physically correct.

In the Kit, call node bridge/aether.cjs reference with this JSON on stdin or use the same argument with aether_reference over MCP.

    {"atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0.74,"y":0,"z":0}],"method":"rhf","basisSet":"sto-3g"}

Look for hit=true, the exact energy in Ha and driver provenance. Changes to atom order, coordinates, charge, multiplicity, frozen core, solver settings, or engine code invalidate the match. The first access builds a memory index, later accesses use the full digest. Read docs/reference-db.json for raw records and docs/reference-check.json for independent numerical results. To reproduce in a scratch copy of the Kit, run

    node bridge/reference-db.cjs generate
    python -I -B -X utf8 tools/verify_reference.py docs/reference-check.json
    node --test tests/catalog.test.cjs

The PySCF implementation uses a fresh singlet RHF reference per geometry and basis and an all-electron MP2 correction. Different integral algorithms, SCF stopping criteria and basis implementations are possible. The absolute energy difference checks this protocol only. Timings include different workflows and do not establish a speed comparison. No ORCA, Gaussian, Q-Chem, GPU or HPC timing is implied.

## Shared PySCF library

Use Node 22.13+ with node:sqlite. Start from .aether-reuse files deliberately exported using Job Center. A local SQLite index retains distinct submissions for the same conditions and drops duplicate record hashes. The digest indexes the normalized input and software versions. An exchange checksum does not authenticate a contributor or validate a scientific result. Keep source and rights information. Use a private local disk, one writer at a time, and encrypted backups as appropriate.

    node bridge/catalog.cjs ingest lab.sqlite "Lab A, reviewed dataset" incoming
    node bridge/catalog.cjs list lab.sqlite
    node bridge/catalog.cjs list lab.sqlite DIGEST
    node bridge/catalog.cjs show lab.sqlite RECORD_HASH
    node bridge/catalog.cjs approve lab.sqlite RECORD_HASH
    node bridge/catalog.cjs lookup lab.sqlite DIGEST
    node bridge/catalog.cjs library lab.sqlite reviewed-snapshot
    node bridge/catalog.cjs export lab.sqlite reviewed-data.jsonl

Replace DIGEST and RECORD_HASH with the full hexadecimal values from list. List uses a 100-record page. Pass the last record hash after the digest as a cursor. Pass an empty digest to page across all records. Ingest checks each payload, version, geometry, convergence and internal digest in a transaction. Approve pins one record for a condition until explicitly replaced. An unapproved digest returns null. Recheck the data and citation before approving. The library command creates a new directory with approved exchange files. Set AETHER_LIBRARY to that absolute path on each participating workstation. Job Center compares the local runtime and settings and requires approval for external hits. Do not store an active SQLite database on a synchronizing network share.

Export writes every packet, including unapproved inputs and energies. Share only with authorization. Home → Calculation database → Load local JSONL previews this file in memory up to 32 MiB and 10,000 records at once. A preview cannot approve or install data. Use the command-line index for larger collections. The static Pages site is a reader. No public writing service or global automatic trust is enabled.
