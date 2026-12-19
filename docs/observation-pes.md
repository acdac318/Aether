# Multistate surfaces for Quantum Observation

Use `aether_research.observation_pes` to scan a molecule or interpolate an
independently computed rectangular grid. NumPy and SciPy support geometry and
interpolation. Computing new surfaces also needs PySCF. For reproducible CPU
timings set BLAS and OpenMP thread counts to one before starting Python.

## Scan a bond and an angle

```python
from aether_research import observation_pes as pes

job = {
    "atoms": [
        {"el": "O", "x": 0, "y": 0, "z": 0},
        {"el": "H", "x": 0.96, "y": 0, "z": 0},
        {"el": "H", "x": -0.24, "y": 0.93, "z": 0}
    ],
    "axes": [
        {"kind": "distance", "atoms": [1, 3], "values": [0.95, 0.97]},
        {"kind": "angle", "atoms": [2, 1, 3], "values": [104, 106]}
    ],
    "method": "CASCI", "basis": "sto-3g", "charge": 0,
    "activeElectrons": 2, "activeOrbitals": 2, "roots": 2
}
surface = pes.calculate(job)
print(surface["trackingReliable"])
print(pes.interpolate(surface, [0.96, 105])["energiesEV"])
```

Coordinates use ångströms and degrees. All atom and initial MO indices start at
one. Angle A–B–C has its vertex at B. The signed dihedral A–B–C–D is the angle
from B→A to C→D projected perpendicular to B→C, positive about B→C by the
right-hand rule. Use strictly increasing values. For a torsion that crosses
180°, unwrap the values first. Interpolation does not wrap across endpoints.

By default only the last atom of an axis moves. Set `"move": [4, 5, 6]` on a
dihedral ending in atom 4 to rotate its entire fragment. Axes are applied in
order starting from the input geometry at every point. If a later axis changes
an earlier target the calculation stops. The rest of the molecule is unrelaxed.

## Read the states

The local solver uses closed-shell RHF and real singlet roots. `CASCI` uses fixed
orbitals within a geometry. Set `"method": "SA-CASSCF"` to optimize common orbitals
for multiple roots, optionally with positive `weights` summing to one. The default
weights are equal. `orbitals` selects the initial active RHF orbitals at each
geometry. Otherwise they follow the doubly occupied inactive orbitals. Check that
the selected active subspace remains physically appropriate. The small example
above tests the workflow. Quantitative predictions require larger basis and
active-space convergence tests.

`energiesEV` follows energy order on the requested product grid. Its last index
is the electronic state. `trackedEnergiesEV` follows states along the traversal
recorded in `frames`. Grid indices in `frames` start at zero. Consecutive points
differ along a single axis. For each pair, the solver forms the cross-geometry
atomic-orbital overlap and transforms it to the two MO bases. Determinants of
occupied submatrices, including inactive orbitals, give the spin-string overlap
matrix D. For real singlets the many-electron overlaps are the contractions of
the preceding CI coefficients with D C Dᵀ for each new CI vector C.

The one-to-one assignment maximizes the sum of squared overlaps. The sign of
each new state is aligned to the corresponding previous state. `rootOrder` and
`phase` record the permutation and sign. `signedOverlap` uses the incoming raw
root order. By default a match needs squared overlap ≥ 0.5 and a lead ≥ 0.1
over alternatives in both its row and its column. Gaps ≤ 0.001 eV also flag
the adjoining steps. Inspect `stepReliable` and `trackingReliable` and refine
ambiguous segments. A sign chosen for a near-zero overlap is arbitrary.
Tracking is path dependent. It does not impose a global gauge around loops.
Positive local gap minima along an axis are reported as
`avoidedCrossingCandidates`. A sampled minimum alone cannot identify an avoided
crossing or a conical intersection.

## Interpolate an independent table

```python
external = {
    "representation": "diabatic",
    "axes": [{"kind": "distance", "values": [1.0, 2.0], "unit": "angstrom"}],
    "potentialEV": [[[1.0, 0.2], [0.2, 2.0]], [[2.0, 0.4], [0.4, 1.0]]]
}
print(pes.interpolate(external, [1.5])["potentialEV"])
```

`load_table` accepts a dictionary or JSON file. Supply one real symmetric matrix
in eV at each point of a diabatic grid. For an adiabatic table supply
`"representation": "adiabatic"` and sorted vectors in `energiesEV`. Values are
interpolated component by component inside the grid. Out-of-range queries and
incomplete grids raise an error. Consistent state labels and phases across an
external diabatic grid are the provider's responsibility.

The electronic calculation produces adiabatic energies.
`nonadiabaticCouplings` is null. Sign alignment cannot supply missing derivative
couplings. For coupled wavepacket dynamics supply a justified diabatic matrix
and check the nuclear kinetic operator separately. Internal angles and torsions
cannot be passed directly to a Cartesian constant-mass propagator.

Run `python tests/observation_pes_test.py` to check geometry, interpolation,
state assignment and the local LiH and water calculations. The two electronic
tests are skipped when PySCF is unavailable.

## Adaptive continuation

Set `maxTrackingPoints` to the number of additional geometries available for tracking. The default is zero. When an adjacent pair fails the overlap or assignment margin check, the solver tries an intermediate geometry on that segment. It keeps both the rejected overlap and the accepted path. Inspect `refinedLinks`, `trackingPoints`, `stepReliable` and `trackingReliable`. A near-degenerate pair still requires independent inspection. An unambiguous chain of local assignments does not demonstrate global path independence or convergence of the electronic model. The Cartesian product of requested energies retains its original shape.
