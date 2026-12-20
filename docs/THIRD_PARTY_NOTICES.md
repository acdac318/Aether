# Aether third-party notices

The Apache License 2.0 applies to the original Aether software. It does not relicense independently authored components, articles, datasets or packages. Retain their notices when distributing them.

## Research source edition

The repository includes the browser source and the study records. The desktop runtime and separately installed engines retain their own licenses.

- GFN2-xTB uses the optional shared library [xtb](https://github.com/grimme-lab/xtb#license), maintained by the Grimme group and contributors, under LGPL-3.0-or-later. The source integration dynamically calls the documented [C API](https://xtb-docs.readthedocs.io/en/latest/capi.html). The Hamiltonian, parameters, self-consistent charge solver and analytic derivatives come from xtb. Aether supplies the loader, displaced geometries, state reuse, validation, Hessian assembly and workflow. This integration includes no xtb library, binaries or parameter files in the Aether source packages. Preserve upstream notices and review the exact runtime and transitive dependencies before any binary redistribution. Cite [GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176).

- The adapted PySCF Properties 0.1.0 NMR module retains the original copyright and Apache 2.0 notice. The adaptation is documented in `docs/properties-license.md` and in `LICENSE-pyscf-properties.txt` in the Python distribution.

## AI marks on the features page

The monochrome OpenAI, Claude and Grok icons come from
[Lobe Icons](https://github.com/lobehub/lobe-icons), @lobehub/icons-static-svg 1.107.0.
The supplied Muse image is a separate brand asset outside the icon license below.
Names and marks belong to their respective owners. Inclusion identifies examples of AI
products and does not imply endorsement or a partnership.

MIT License

Copyright (c) 2023 LobeHub

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

## Web edition

- The embedded Google Sans Latin font carries the SIL Open Font License 1.1. The complete notice accompanies the font in the HTML and in `google-sans-OFL.txt` in the Pages distribution. The source copy is `art/google-sans-OFL.txt`. [Font listing](https://fonts.google.com/specimen/Google+Sans).
- The visitor map uses Natural Earth map data. [Public-domain terms](https://www.naturalearthdata.com/about/terms-of-use/).
- Research examples and benchmarks identify the methods, measurements and publications they draw on. Aether's licence covers the original program code. Inspect the cited sources before reusing third-party material separately.
- The package guide concerns independently distributed extensions. Its suggested CC BY 4.0 grant for eligible package material does not set the licence of Aether or override the terms of other packages.

## Research and desktop editions

- GFN2-xTB uses the optional shared library [xtb](https://github.com/grimme-lab/xtb#license), maintained by the Grimme group and contributors, under LGPL-3.0-or-later. The source integration dynamically calls the documented [C API](https://xtb-docs.readthedocs.io/en/latest/capi.html). The Hamiltonian, parameters, self-consistent charge solver and analytic derivatives come from xtb. Aether supplies the loader, displaced geometries, state reuse, validation, Hessian assembly and workflow. This integration includes no xtb library, binaries or parameter files in the Aether source packages. Preserve upstream notices and review the exact runtime and transitive dependencies before any binary redistribution. Cite [GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176).

- The adapted PySCF Properties 0.1.0 NMR module retains the original copyright and Apache 2.0 notice. The adaptation is documented in `docs/properties-license.md` and in `LICENSE-pyscf-properties.txt` in the Python distribution.
- Standalone web releases do not distribute Python interpreters, PySCF, Psi4, ORCA or Gaussian executables. External engines, optional user-installed adapters, basis datasets and native runtimes have separate terms. Review the actual components of each desktop build before releasing it.
