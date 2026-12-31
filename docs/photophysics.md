# Which state did the excitation reach?

A vertical excitation changes the electronic state while the nuclei stay at their initial coordinates. In a ΔSCF calculation the occupied orbitals are allowed to relax. Aether starts from restricted Hartree–Fock (RHF), promotes an alpha electron and follows the selected occupation by maximum overlap in an unrestricted calculation. PySCF runs the SCF iterations. The desktop command is **ΔSCF · MOM / GMH**.

## Start with molecular LiH

Run this script in the environment from the [installation guide](README.md#run-your-first-calculation).

~~~python
import aether_research as ae

job = {
    "kind": "DeltaSCF",
    "atoms": [
        {"el": "Li", "x": 0, "y": 0, "z": 1.60},
        {"el": "H", "x": 0, "y": 0, "z": 0},
    ],
    "method": "rhf", "basis": "sto-3g", "charge": 0, "multiplicity": 1,
    "occupied": 0, "virtual": 0, "roots": 1, "maxCycle": 80,
    "cores": 1, "memoryMB": 512,
}
result = ae.quantum_study(job)
for state in result["states"]:
    if state["converged"]:
        print(state["excitationEV"], state["oscillatorStrength"])
    else:
        print("Rejected state", state["occupied"], state["virtual"])
~~~

The input coordinates are in ångströms. Zero offsets select the highest occupied and lowest unoccupied orbitals. More roots try successively higher virtual orbitals. This ordering does not guarantee increasing excitation energies. Choose a basis with enough virtual orbitals. Repeat with a larger basis and inspect the state identity before interpreting an energy.

## Read the checks

- `scfConverged` records numerical convergence. `converged` also tests occupation changes, overlap with the target and ground state, positive excitation energy and duplicates. Rejected transitions have no assigned intensity.
- `s2` diagnoses spin mixing in the unrestricted determinant. Check the weight of the projected `singlet` result when available. Spin projection alone cannot establish that the electronic state is correct.
- `excitationEV` is an energy difference. `oscillatorStrength` is the dimensionless length-gauge intensity. `transitionDipoleAU` is given in atomic units. Orbital phases affect the sign of a transition dipole.
- `couplingEV` estimates a two-state generalized Mulliken–Hush coupling. A missing value means the dipoles do not support this estimate. A coupling alone does not determine a reaction rate.

Inspect the [occupation constraints](../source/bridge/theory.py) and [property implementation](../source/bridge/photophysics.py). For the separate periodic calculation of a gap along a phonon displacement, see [frozen phonons](vibronic.md).

## Reusing integrals at fixed geometry

For several excitations at the same geometry, standard RHF and UHF references using the same integrals can share the overlap matrix, core Hamiltonian and singlet projection quadrature. Each candidate retains its own occupancy, SCF, spin and state checks. These matrices are never carried to another molecule or displacement.
