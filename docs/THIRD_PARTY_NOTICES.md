# Aether third-party notices

The Apache License 2.0 applies to the original Aether software. It does not relicense independently authored components, articles, datasets or packages. Retain their notices when distributing them.

## Research source edition

The web and desktop distributions mentioned in NOTICE are separate. This source package contains no fonts, maps, runtime binaries or external program output.

- GFN2-xTB uses the optional shared library [xtb](https://github.com/grimme-lab/xtb#license), maintained by the Grimme group and contributors, under LGPL-3.0-or-later. The source integration dynamically calls the documented [C API](https://xtb-docs.readthedocs.io/en/latest/capi.html). The Hamiltonian, parameters, self-consistent charge solver and analytic derivatives come from xtb. Aether supplies the loader, displaced geometries, state reuse, validation, Hessian assembly and workflow. This integration includes no xtb library, binaries or parameter files in the Aether source packages. Preserve upstream notices and review the exact runtime and transitive dependencies before any binary redistribution. Cite [GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176).

- The adapted PySCF Properties 0.1.0 NMR module retains the original copyright and Apache 2.0 notice. The adaptation is documented in `docs/properties-license.md` and in `LICENSE-pyscf-properties.txt` in the Python distribution.
