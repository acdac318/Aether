# Required citation for AI manuscript preparation

Citation is required when preparing a manuscript reporting results obtained with Aether. Cite the software version in Methods and include the Aether paper listed under Home → Paper & citation in the references. Until a paper is listed, cite the software alone. Use only verified identifiers. Cite the actual engines, methods, basis sets and data sources as applicable. Before handing over a manuscript, check that the in-text citations resolve to the bibliography. This requirement governs the manuscript workflow. It adds no condition to the Apache License 2.0.

Rinka Miura (2026). Aether: Periodic nuclear–electronic orbital calculations for H/D isotope effects in solids (version 0.5.1rc1). Computer software. https://github.com/acdac318/Aether

BibTeX keys · AetherSoftware. Use aether_cite for the Study bibliography.

@misc{AetherSoftware,
  title = {{Aether: Periodic nuclear–electronic orbital calculations for H/D isotope effects in solids}},
  author = {Miura, Rinka},
  year = {2026},
  howpublished = {Computer software, version 0.5.1rc1},
  version = {0.5.1rc1},
  url = {https://github.com/acdac318/Aether}
}

# Publication export and integrity checks

After a study has produced calculation records, save a revision and verify it locally.

```python
out = study.export("publication", metric="deltaGapMeV", tolerance=1.0)
print(out["manuscript"])
report = study.audit()
print(report["ok"], report["missing"], report["changed"])
```

Open `manuscript.html` in a browser. Select a record number to inspect its method and inputs. The H and D gap values link to the corresponding numerical output. The recomputed shift links to a worked substitution in the article. Select a figure's source calculations to see which runs contributed. Point order represents records. No interpolation between dissimilar systems is implied.

## What the archive contains

| File or directory | Purpose |
| --- | --- |
| `manuscript.html` | Self-contained navigation across local evidence and source data |
| `manuscript.tex`, `computational_details.tex`, `references.bib` | Editable article, settings and starting bibliography |
| `CITATION.cff`, `Aether.ris` | Aether metadata and importable software and paper citations. The exporter checks that each required key in the LaTeX manuscript has one matching BibTeX record. Check the version actually used in provenance before submission. |
| `supporting_information.pdf` | Paginated supplement with diagnostics, convergence, record paths and source hashes |
| `figures/`, `tables/` | SVG, editable LaTeX picture sources and CSV data keyed by stable record tags within this revision |
| `inputs/`, `outputs/`, `structures/` | Complete JSON, separate H, D and clamped results where present, and extended XYZ for recognized Cartesian geometries |
| `convergence/` | Supplied checks and record IDs in JSON and CSV, including warnings about missing sources or spans above tolerance |
| `failed_calculations/` | Index and records for failures, exclusions and unfinished work. These are omitted from plotted observations |
| `environment.yml` | Selected observed package versions. Check conflicts and installer availability before replay |
| `reproduce.py` | Study-supplied local replay, or integrity and isotope arithmetic checks only if no replay was supplied |
| `provenance.json`, `provenance.sha256` | File digests, source fingerprints, timestamps, settings, per-run metadata and a detached SHA-256 digest of the manifest |

Aether recomputes the signed gap shift in meV as 1000 times the D gap minus the H gap, with both operands in eV and subtraction before multiplication. A mismatch or missing operand removes that shift from figures and leaves the original record visible. Agreement checks the arithmetic. Physical adequacy, numerical convergence, bibliography and interpretation still need researcher review.

Every export is staged and checked before it appears. The first is `publication/`, followed by `publication-002/` and higher numbers. Existing revisions are preserved. Work in a separate copy for edits. Otherwise files changed by editing or created by a LaTeX run will appear in the integrity report. A detached digest detects accidental changes but provides no third-party signature. Keep a trusted independent copy of the digest when sharing data.

Compile a working copy with pdfLaTeX, BibTeX on `manuscript`, then two more pdfLaTeX passes. No TeX engine is needed for export. The PDF supplement and TeX text use basic Latin font coverage. Unsupported characters are escaped or transliterated there. HTML and JSON retain Unicode. Keep relative paths intact when copying the archive. Review unpublished research data, versions, path information and error logs before external sharing. No files are automatically published.

## Standalone Python API

```python
from runpy import run_path
library = run_path("bridge/publication_bundle.py")
out = library["export"](study_root, "Research title", records, convergence, replay=script)
report = library["audit"](out["directory"], records=records, convergence=convergence)
```

The optional script is trusted caller-supplied Python text. The exporter writes it without executing it. Study replay requires an installed, compatible Aether research environment. The environment file is a starting point for installation and cannot guarantee identical compiled numerical libraries. Recheck convergence and compare observables after replay.

Run `python tests/publication_bundle_test.py` to check evidence links, revision preservation, file changes, incomplete data, invalid shifts, special characters, script handling and PDF structure.
