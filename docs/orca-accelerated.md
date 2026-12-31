# Independent ORCA input and density checks

Run checkout commands from `source/` unless specified otherwise.

Use ORCA Native to preserve a validated ORCA deck. The optional PySCF
path below provides independent numerical comparisons. It never rewrites a
deck, chooses a replacement Hamiltonian, launches ORCA or certifies migration.

## Inspect or compare

Install Node.js and PySCF locally. From the Aether source directory, use Python
with `bridge` on sys.path. In a packaged installation, import from aether_research.

```python
from orca_accelerated import audit, calculate

deck = """! RHF STO-3G NoRI EnGrad
* xyz 0 1
H 0 0 0
H 0 0 0.74
*
"""
review = audit(deck, expected_ao=2)
if review["allowed"]:
    result = calculate(deck, expected_ao=2)
    print(result["energyHa"], result["gradientHaPerBohr"])
else:
    print(review["blocked"])
```

The fixed local Node parser consumes the source on stdin. It checks the
lossless round trip, including custom shells, before PySCF resolves any
orbital assignments. The audit reports the deck digest, SCF controls, atom
indices, per-centre orbital counts and hashes of shell definitions and
normalized PySCF contractions. The most specific definition takes precedence
in the order atom, element, global basis. Coefficients and exponents are
parsed as doubles. PySCF groups shells by angular momentum, orders primitives
and normalizes its contractions. Matching counts alone cannot establish
matching ORCA contractions, spherical-harmonic phases or MO ordering.
Inspect the reference basis printout and independent overlap checks before
interpreting a result. Unavailable local data files block the check.

| ORCA request | Local treatment |
| --- | --- |
| Singlet HF or RHF, gas-phase SP or EnGrad | Independent PySCF RHF energy and optional analytic gradient |
| NewGTO per element or atom | Built-in local basis data or explicit shells, spherical representation |
| PBE0, HYB_GGA_XC_PBEH | Inspect installed LibXC component ID and exchange fraction |
| HYB_GGA_XC_BHANDH and HYB_GGA_XC_BHANDHLYP | Inspect distinct component IDs even where exchange fractions coincide |
| SMD, CPCM, def2/J, D3BJ, RIJCOSX, nondefault grids, TRAH, explicit SCF/geometry controls, orbital guesses, restarts, open shells, DFT | Retain the ORCA route. No PySCF substitution |

A positive safeNative flag concerns parsing only. ORCA runtime and restart
attachments need separate checks. Independent RHF runs use one OpenMP
thread, energy threshold 1e-12 Eh, orbital gradient norm threshold 1e-9,
direct SCF screening 1e-14 and at most 100 cycles. Failure to converge,
failure of the final gradient check or removal of orbitals rejects the run.
The audit accepts up to 128 centres and 2048 AOs. The small validation solver
requires at most 128 AOs and a minimum overlap eigenvalue above 1e-8.
These are local comparison limits. The native solver retains its own inputs.
Validate the occupied state and stability separately.

## Density, spin and state tracking

Use local, trusted all-electron Molden exports, made with the user's licensed
engine. Supply physical charge and multiplicity and verify each source
digest. For the following functional example the user supplies a closed
shell and two candidate doublet anions with identical centres and basis.

```python
from orca_density import Densities, from_molden, subspace_overlap

ref = from_molden("closed.molden.input", charge=0, multiplicity=1)
seeds = {k: from_molden(k+".molden.input", charge=-1, multiplicity=2,
                        expected_ao=ref.mol.nao_nr())
         for k in ("forward", "reverse")}
print(subspace_overlap(seeds["forward"], seeds["reverse"]))
report = Densities(ref, seeds).convergence(
    [-10.]*3, [[20.,0,0],[0,20.,0],[0,0,20.]],
    [(128,128,128),(160,160,160)], {"fragment":[0,1]},
    tolerance=0.001, block=2048)
```

Adapt the origin, extent, atom selection and mesh to the system. The example
does not establish a converged box. Midpoint quadrature uses bohr, with the
three supplied edge vectors spanning the whole box. Voxel ownership uses
nearest nuclei and zero-based indices, with ties assigned to the first atom.
Confirm the same region convention in the reference analysis. Signed
electron differences are target minus reference. Spin is target alpha minus
beta. Check the integrated whole-box residuals, region changes, box
expansion, spin contamination and sensitivity to the region convention.
The last grid-pair check is numerical only. A small residual cannot establish
state identity or convergence of an energy surface.

For multiple seeds on the same geometry, pass `compare_to="forward"` to
`convergence` with a target of that name. Each run also integrates the pointwise
absolute density and spin differences against the selected target. The signed
regional differences may cancel even when the occupied subspaces are orthogonal.
The report includes occupied principal cosines and spin-squared differences.
Unconverged grids have no regional pass verdict. The target-state field is
always unresolved until reviewed against the scientific protocol.

Occupied orbitals must pass overlap-metric orthogonality and electron-count
checks before sharing an AO evaluation. Use separate densities for changed
geometry. Cross-centre occupied overlaps provide principal cosines and a
determinant magnitude for tracking the same electron sector. Check atom
correspondence and coordinate frames first. Bond forces are projected for a
symmetric bond displacement at fixed midpoint with gradients in Eh/bohr.
Only real collinear determinants and integer occupations are supported. Do
not use this reader to infer ECP, mixed representation or spinor conventions.

## Reproduce the local controls

```text
python tests/orca_accelerated_test.py
python tests/orca_density_test.py
python tools/bench_orca_density.py --points 4096 --repeats 9
```

Tests cover generated decks, central energy differences, malformed inputs,
linear dependence, Molden round trips, orbital rotations, state mismatches
and a normalized one-electron density. The benchmark times synthetic
S-orthonormal determinants using one thread. It separates orbital contraction
from AO evaluation. It does not include electronic-state preparation, SCF,
file conversion, region assignment, or communication.
