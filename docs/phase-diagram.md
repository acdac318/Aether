# Phase stability and ideal battery voltage

The [worked example](../source/examples/phase-diagram.json) uses **invented energies** to make every result easy to check. It is not a prediction for lithium or graphite. Run it from the Aether directory with a Python environment containing NumPy and SciPy.

    import json, runpy
    from pathlib import Path
    calculate = runpy.run_path("bridge/phase_diagram.py")["calculate"]
    q = json.loads(Path("examples/phase-diagram.json").read_text())
    result = calculate(q)
    print(result["onHull"], result["battery"]["steps"])
    del q["battery"]
    print(calculate(q)["lowerFacets"])

The script also accepts a UTF-8 JSON request on standard input.

## Energy convention

Supply 2–400 phases spanning 2–8 elements. Each phase has a unique name, a composition mapping element symbols to positive stoichiometric counts, and energyEV for that entire composition. For example, the energy for LiC12 covers 13 atoms. When starting from eV/atom, multiply by that count. Include a pure reference for every element. The lowest supplied elemental energy per atom sets its zero. Polymorphs can share a composition but must have different names.

Use a consistent Hamiltonian, energy convention and set of corrections. Aether does not reconcile incompatible calculations. At fixed temperature and pressure, supply consistent Gibbs free energies to compare phases under those conditions. Static energies alone give a static approximation. The result is a composition diagram at the supplied conditions. It cannot infer a temperature-dependent phase boundary from one set of energies.

The solver subtracts elemental references and minimizes the energy over nonnegative mixtures at fixed composition. A check on both composition balance and the dual solution guards against numerical failure. The [energy above hull](https://docs.materialsproject.org/frequently-asked-questions/glossary-of-terms) is returned in meV/atom. A phase within 10⁻⁸ eV/atom is marked onHull. This is a numerical threshold. It does not account for missing competitors or uncertain energies.

Each phase includes a decomposition by atomic fractions and the equivalent formula units per target atom. The synthetic alternative LiC6 is 50 meV/atom above its lower-energy polymorph. Li3C24 is 10 meV/atom above a mixture of LiC12 and LiC6. Multiple mixtures can tie. The solver returns one minimizing mixture.

For binary and ternary systems lowerFacets lists lower edges and triangles by phase name. Ternary coordinates in ternaryXY place the three elements in alphabetical order at the left, right and upper corners. Triangulation inside a coplanar face can be nonunique. The composition-constrained minimization remains the stability test in every dimension.

## Voltage and capacity

Add battery with ion, valence, host, maxX and hostMassGmol. The host excludes the inserted species and represents one starting formula unit. For each x between 0 and maxX the solver minimizes the total reference-subtracted energy of host + x ion. All phases compete, including mixtures off the direct insertion line. The elemental reference for the ion should represent the electrode metal.

LP dual solutions give supporting straight lines along this path. Intersecting them and minimizing again at the intersection locates changes of slope without choosing an x grid. Voltage is −ΔE/(z Δx) for energies in eV per host formula and z electrons per ion. In the example the relative energies at x = 0, 0.5 and 1 are 0, −0.3 and −0.4 eV per C₆. Thus the plateaus are 0.60 and 0.20 V.

Only positive-voltage uptake contributes to capacity. At zero voltage the incoming metal can accumulate as a separate phase. The code reports z F Δx/(3.6 M) mAh/g with initial host molar mass M in g/mol and the [Faraday constant](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=44). Optional ionMassGmol gives a second capacity per mass including inserted ions. The example gives 371.90 mAh/g of host and 339.23 mAh/g including Li. Average voltage weights each interval by transferred charge. Ideal energy is reported in Wh/kg of initial host.

These results describe a single equilibrium electrode. They do not model reaction rates, accessibility, irreversible capacity loss, hysteresis, electrolyte breakdown or full-cell mass.

Run python tests/phase_diagram_test.py for analytic controls, including narrow plateaus, a divalent conversion reaction, metallic coexistence, formula rescaling and element-wise reference shifts.
