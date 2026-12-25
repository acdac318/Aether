<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="aether-dark.svg">
    <img src="aether-light.svg" width="640" alt="Aether">
  </picture>
</p>

<p align="center"><a href="https://acdac318.github.io/Aether/"><strong>Official website</strong></a> · <a href="https://acdac318.github.io/Aether/Aether.html">Open workspace</a> · <a href="#run-your-first-calculation">Quick start</a> · <a href="#validation">Validation</a> · <a href="https://acdac318.github.io/Aether/for-ai.html">For AI</a> · <a href="#cite-aether">Cite Aether</a></p>

**Aether is fully open-source quantum chemistry software** for exploring molecular structure, spectra and reactions. It treats light nuclei quantum mechanically, so you can study how replacing hydrogen with deuterium changes proton transfer or a crystal’s electronic structure.

## Run your first calculation

[Open the browser workspace](https://acdac318.github.io/Aether/Aether.html), enter `O` as a SMILES string for water and run a single-point calculation. Select an orbital to see its shape.

Or run the [water example](../source/examples/water-rhf.json) from the repository root with Node.js 22 or later in Bash or zsh.

~~~sh
node source/bridge/aether.cjs calculate < source/examples/water-rhf.json
~~~

For this geometry, RHF/STO-3G gives **−74.962992 Ha** and a dipole of **1.725410 D**. [PowerShell and Python setup](walkthrough.md#run-your-first-calculation) · [Connect an AI agent](walkthrough.md#connect-an-ai-agent)

## Explore a study

- [Follow a proton after light absorption](https://acdac318.github.io/Aether/hbq.html) and compare hydrogen and deuterium transfer times.
- [Reproduce the LiH/LiD study](walkthrough.md#isotope-effects-in-crystals) and see why the calculated band-gap shift can change sign.
- [Compare classical and quantum solvers](method-comparison.md) using the same orbitals and Hamiltonian.

## Validation

[390 molecular calculations across 159 systems](VALIDATION.json) agree with independently converged PySCF results within the [test tolerances](validation-protocol.md). See the [periodic NEO comparison with CP2K](../source/paper/README.md) and [instructions for rerunning the checks](walkthrough.md#check-the-evidence-in-a-few-minutes).

## Cite Aether

Record the [version](../source/bridge/VERSION) and commit used. [Manuscript and supporting information](Aether-manuscript.pdf) · [CFF](CITATION.cff) · [BibTeX](CITATION.bib) · [RIS](CITATION.ris)

[Research guide](walkthrough.md) · [Changelog](changes.md) · [Issues](https://github.com/acdac318/Aether/issues) · [Apache 2.0](../LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Privacy](privacy.md)
