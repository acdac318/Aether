<p align="center">
  <picture>
    <source media="(min-height: 860px) and (prefers-color-scheme: dark)" srcset="aether-dark.svg">
    <source media="(min-height: 860px)" srcset="aether-light.svg">
    <source media="(min-height: 823px) and (prefers-color-scheme: dark)" srcset="aether-dark-medium.svg">
    <source media="(min-height: 823px)" srcset="aether-light-medium.svg">
    <source media="(min-height: 793px) and (prefers-color-scheme: dark)" srcset="aether-dark-standard.svg">
    <source media="(min-height: 793px)" srcset="aether-light-standard.svg">
    <source media="(prefers-color-scheme: dark)" srcset="aether-dark-short.svg">
    <img src="aether-light-short.svg" alt="Aether">
  </picture>
</p>

<p align="center"><strong><a href="https://acdac318.github.io/Aether/">Official website</a></strong> · <a href="privacy.md">Privacy &amp; cookies</a></p>

<p align="center"><strong>Fully open-source, general-purpose computational chemistry software</strong></p>

Aether is a general-purpose computational chemistry platform with particular strengths in photochemistry, proton transfer and isotope effects. Explore how a molecule absorbs light, trace a proton through a hydrogen bond, or predict how replacing hydrogen with deuterium changes a spectrum. You can also optimize structures, study electronic states and compare material properties. Saved results let you revisit the evidence behind a prediction without repeating the electronic calculation.

[Run your first calculation](#run-your-first-calculation) · [Explore methods](methods.md) · [Connect an AI agent](#connect-an-ai-agent) · [Read the paper (PDF)](Aether-arXiv.pdf) · [Cite Aether](#cite-aether)

## Run your first calculation

Use Python 3.10 or later on a platform supported by PySCF. From the repository root, create a virtual environment and install Aether with its numerical dependencies.

~~~sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
~~~

Run this example from the same directory. The [input](../source/examples/periodic-neo.json) describes a lithium hydride crystal. One calculation fixes the nuclei in place. The next two allow hydrogen (H) or deuterium (D) to spread around each selected site.

~~~python
import json
from pathlib import Path
import aether as ae

job = json.loads(Path("source/examples/periodic-neo.json").read_text(encoding="utf-8"))
result = ae.crystal_study(job)
for isotope in ["clamped", "H", "D"]:
    print(isotope, result[isotope]["gapEV"], "eV")
print("D minus H", result["deltaGapMeV"], "meV")
print("SCF convergence", result["converged"])
print("Physical convergence", result["physicalConvergence"])
~~~

The last two lines answer different questions. Did the equations converge for this input? Would the predicted shift survive a change in basis, grid or sampling? The small example tests the installation. Use the [periodic NEO guide](periodic-neo.md) to plan the checks for a research calculation.

## What can I study?

Start with [water and heavy water](water-hd.md) to compute anharmonic spectra and compare two nuclear–electronic orbital solvers.

- [Nuclear quantum effects](methods.md#nuclear-quantum-effects) — How does isotope substitution change a crystal?
- [Molecular structure and spectra](methods.md#molecular-structure-and-spectra) — How do molecules move and interact with light?
- [Proton transfer and tunnelling](methods.md#proton-transfer-and-tunnelling) — Which path can a proton take?
- [Automation and parallel runs](methods.md#automation-and-parallel-runs) — How do I repeat a study across many inputs?

## Connect an AI agent

Configure a local Model Context Protocol (MCP) client to launch the following command from the repository root. Choose a private study directory outside the checkout.

~~~sh
python -I -B source/bridge/study_mcp.py --root /path/to/private-studies
~~~

Ask the client to list `aether_capabilities`. The [Study interface](../source/bridge/study_api.py) keeps inputs, results and decisions together so you can resume the work later.

## Cite Aether

[Aether: Paired periodic nuclear–electronic orbital calculations for isotope effects in solids](Aether-arXiv.pdf) · Preprint with supporting information

Version 0.5.0 · [Citation](../CITATION.cff) · [BibTeX](CITATION.bib) · [RIS](CITATION.ris)

The **Aether research engine is fully open source** under the [Apache License 2.0](../LICENSE). This repository includes the Python engine, local study server, MPI driver, molecular renderer and [tests](methods.md#run-the-tests). Desktop and Web applications are distributed separately. External libraries retain their own licenses. See the [copyright notice](NOTICE) and [third-party notices](THIRD_PARTY_NOTICES.md).
