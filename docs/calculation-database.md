# Contributing calculations from your own GitHub repository

Open **Home → Calculation database → Add results from GitHub or a file**. Copy the prompt in your language and attach your actual results to the assistant you use. You can also create the file directly. Test your file with **Open file** before sharing it.

## Calculation records

Save UTF-8 JSON containing a record, an array of records, or one record per line in JSONL. This example is the H₂ reference calculation at 0.74 Å in [the bundled data](reference-db.json).

```json
{
  "format": "aether.calculation.v1",
  "name": "Hydrogen",
  "input": {
    "method": "rhf",
    "basisSet": "sto-3g",
    "charge": 0,
    "multiplicity": 1,
    "atoms": [
      {"el": "H", "x": 0, "y": 0, "z": 0},
      {"el": "H", "x": 0.74, "y": 0, "z": 0}
    ]
  },
  "energy": -1.1167593073689408,
  "unit": "Ha"
}
```

Use your actual total energy in hartree and Cartesian coordinates in ångström. Include a method string and optionally a basis string. Method names are free text. Give different isomers distinct names. Provide source, license, software version, state, convergence status, numerical settings and uncertainties where available. Additional JSON fields are retained for inspection. Aether also reads existing `aether.catalog-row.v1` exports. The browser preview accepts up to 32 MiB and 10,000 records per file.

## Preview and list a dataset

1. Check that you have permission to publish the data. Remove private paths, credentials and unpublished material. Upload the file to **your own** public GitHub repository.
2. Open the file on GitHub and copy its link. For a stable reference, replace the branch in the link with the exact commit ID.
3. Paste the link into Calculation database and choose **Load from GitHub**. The page accepts GitHub file links and raw.githubusercontent.com links. It fetches only the requested file, without credentials. The viewer never sends local results to GitHub.
4. To offer the link to all users, open a pull request adding an object to the `sources` array of [database-sources.json](database-sources.json). Replace the placeholders below, including the full 40-character commit ID.

```json
{"url":"https://github.com/OWNER/REPO/blob/FULL_COMMIT_ID/results.json"}
```

After review and a site rebuild, users can load the listed dataset by choosing its repository. The contributor retains the file in their repository. A replacement requires a new commit link and review. Availability depends on that repository remaining public.

## Data and scientific checks

Built-in energies come from [reference-db.json](reference-db.json). Their independent PySCF comparisons are matched by input digest from [reference-check.json](reference-check.json). Both are embedded at build time for offline browsing. The displayed signed difference is Aether minus PySCF, in hartree.

Imported data appears alongside the bundled records, marked as unverified. It stays in the current tab until reset or reload. A displayed GitHub link identifies the source file. Inclusion in the link index does not certify the numerical results or approve them for automatic reuse. See [the calculation library](catalog.md) for separate reuse controls.
