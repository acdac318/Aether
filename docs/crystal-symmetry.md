# Symmetry and irreducible meshes

[Open the diamond input](../source/examples/crystal-symmetry.json) to examine two carbon sites in a primitive cell. Aether finds 48 space operations, one atomic orbit and 29 representatives of the 512 points on the Γ-centered 8³ mesh. PySCF independently recovered the same operations, point group m-3m and membership of every k point in this test. The sampling ratio is 17.66 to one. The speed of an electronic calculation was not measured.

## Inputs

Use a right-handed 3 × 3 cell with lattice vectors as rows. Give atoms as objects containing el and Cartesian x, y, z in Å. Optional labels assigns each site another string, so only sites matching both element and label can interchange. This can preserve distinct isotopes, substituted sites or inequivalent chemical roles. Supply all atoms, including any disordered guests and protons that break the symmetry of a framework.

- mesh gives three integer subdivisions. Each axis allows 1 through 128, with at most 32,768 points total.
- shift gives three zeroes or ones. Each one shifts its axis by half a mesh step.
- toleranceA defaults to 10⁻⁵ Å. Coordinates are never silently symmetrized. Check the maximum site and metric errors in operations and repeat with a tighter tolerance.
- timeReversal defaults to true for nonmagnetic models. Disable it for states lacking time reversal. Atomic coordinates alone cannot establish the symmetry of a Hamiltonian with fields or spin order.
- crossCheck can be auto, none, pyscf or spglib. Automatic verification uses the installed [spglib dataset](https://spglib.readthedocs.io/en/stable/dataset.html) when available, otherwise PySCF. Automatic checks skip cells above 128 atoms. Explicit requests require the selected library. The local tests used PySCF. The optional spglib path was not exercised.

## How symmetry is checked

The initial trial translation aligns one anchor site. Two sites displaced in opposite directions can then appear twice as far apart as their individual residuals. The search allows for that offset before fitting the common translation. The final Cartesian error of every returned operation must still satisfy the requested `toleranceA`. If rounding a nearly integral translation to zero would violate that limit, the fitted value is retained.

On a larger cell a small set of probe sites can reject impossible translations early. Every surviving operation must match the full motif with a one-to-one permutation of the correct site labels. To verify closure, Aether checks right multiplication of every operation by each generator, comparing full permutations as well as integer rotations. All operations must be reachable from the identity. Associativity then gives closure for every product, including translations.

The dual transform uses integer cofactors for unimodular matrices. When an operation maps a mesh point to a smaller linear index, the original index can no longer be a representative. The solver follows these decreasing links to the orbit minimum and counts each full-mesh point exactly once.

## Using the weights

    from pathlib import Path
    import json, runpy
    q = json.loads(Path("examples/crystal-symmetry.json").read_text())
    r = runpy.run_path("bridge/crystal_symmetry.py")["calculate"](q)
    print(r["summary"], r["verification"])
    points = r["irreducibleK"]
    print([(p["k"], p["weight"]) for p in points[:3]])

For a scalar invariant under the retained operations, sum each representative value times its weight. To expand the result, fullToIrreducible gives the zero-based representative index at each full-mesh point. The full mesh has the last coordinate varying fastest. Its fractional coordinates are (index + shift/2)/mesh modulo integers. Reported representative coordinates lie in [−½, ½). Multiplicity divided by the full point count gives the weight. Atom numbers and permutations are one-based.

The calculation enumerates integer lattice isometries using bounds from the dual lengths. It tests each candidate translation on the motif, verifies the one-to-one species mapping and checks closure of the permutations and rotations. For fractional row coordinates the spatial map is f′ = f R + t. The reciprocal map is k′ = k R⁻ᵀ. Aether retains only operations mapping the entire shifted mesh to itself by integer arithmetic. Translations affect phases for wavefunctions. These scalar weights alone do not reconstruct wavefunctions, vector observables, site-projected densities or symmetry-broken solutions.

Use the verification status to distinguish independent agreement from skipped or unavailable checks. A mismatch or error prevents a verified result. A strongly skewed basis can exceed the reference search range. Reduce the basis or supply a better-conditioned cell before relying on the weights. Limits include 4,096 atoms and 512 operations. Repeated motifs and ill-conditioned cells have additional work limits.

Run python tests/crystal_symmetry_test.py for the full-vs-reduced integral of a symmetry-invariant function, conventional-cell translations, broken equivalence from site labels, half shifts, an anisotropic mesh, nontrivial integer basis transforms, time reversal and optional PySCF verification. The diamond shell test gave 1.293277531425518 over the complete mesh and 1.2932775314255183 with the reduced weights, an absolute difference of 2.22 × 10⁻¹⁶. These tests contain no ice or electronic calculations.
