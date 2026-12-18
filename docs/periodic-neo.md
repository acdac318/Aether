# Periodic localized-nucleus mean field

Run `python -I -B -X utf8 source/bridge/periodic_neo.py < source/examples/periodic-neo.json`. See [the original periodic NEO work by Xu et al.](https://doi.org/10.1063/5.0088427) for background. The following restricted model has its own implementation, basis and approximations. The sample is an exploratory LiH calculation.

## Hydrogen interaction for comparisons with other codes

Set `"bareHydrogen": true` on the top-level periodicNEO job to use the bare Coulomb potential for every hydrogen, including clamped H. This removes H from the pseudopotential map. Other species retain GTH-PADE. The selected nuclear sites still come from the one-based list `sites`. The result includes `hydrogenPotential` with the value `bare Coulomb`. The default remains GTH-PADE for all atoms.

Use this option for radial single points with no EPC, translation folding, angular functions, separable AO mode, gradient or optimization. The compact GTH basis in the basic example is a control for matching calculations across implementations. Check the electronic basis near a bare proton before interpreting observables. This choice changes the physical Hamiltonian and must be held fixed across both members of a comparison.

For an independent study of X-point gaps with GTH-PBE, see [screened exchange in LiH and LiD](lih-screened.md).

## Electronic and nuclear degrees of freedom

Each simulation contains three calculations using the same fixed Bravais lattice and clamped site positions. The control uses point centers with GTH-PADE pseudopotentials. For each of the two isotopes, the periodic electronic and quantum nuclear densities are solved together. Each selected site carries one distinguishable orbital, repeated throughout the crystal. The electronic density can relax differently for H and D. All selected sites change isotope together. Unselected H atoms remain clamped.

Electrons use spin-restricted Bloch orbitals in GTH-SZV, GTH-DZVP, GTH-TZVP or GTH-TZV2P, LDA/VWN, a uniform periodic quadrature and the Coulomb potential on nonzero reciprocal vectors. Time-reversal related k points have the same eigenvalues and real local density in this model. Their multiplicities are included in energies and density integrations. Results list the full unshifted mesh. The Python solver checks the requested memory against this cell, basis, number of sites, mesh, solver workspace and output size. Site, quantum nucleus, AO and k-point counts have no separate fixed cutoffs. The optional cubic projector still has its own grid limits. The input and result sizes accepted by graphical or network bridges can differ from in-process Python.

The default nuclear basis is a variational linear combination of normalized s Gaussians centered at the specified site. Exponents are in inverse bohr squared. The probability product of two primitives with exponents a and b equals their overlap times a normalized spherical Gaussian with Cartesian variance v = 1 / [2(a+b)]. Its reciprocal-space form factor is exp(−v|G|²/2). The solver convolves the entire local H pseudopotential with this form factor. A nonlocal H potential is rejected. Each nuclear kinetic integral is the overlap times 3ab / [M(a+b)] in atomic units.

## Periodicity and feedback

The nuclear repulsion starts from the periodic point-ion Ewald energy. For a pair of Gaussian charge distributions at distance R, the real-space change is −erfc(R/√(2(v_i+v_j)))/R times their charges. A clamped site has zero variance. The pair sum retains other cells and omits the same-site same-cell interaction. The reciprocal convention also contributes 2π(v_i+v_j)/Ω to the periodic pair difference, including the regular part for self images. The sum uses a nine-standard-deviation real-space cutoff. The one-center compensator is 2π Z_total v_i / Ω for unit quantum charges. The electronic convolution is referenced to the original GTH zero component.

For each electronic iterate the code updates the generalized nuclear eigenproblems with the current electron density and fields of other sites and images. The energy includes nuclear kinetic energy, electron–nuclear potential differences and the corrected periodic ion energy. A Pulay extrapolation of the electronic operator is used. Convergence requires total-energy change below toleranceHa and maximum electronic operator residual below ten times that value. Nonconverged calculations or a nonpositive sampled insulating gap with the specified resolution are rejected. Inspect trace, electron count, gridOverlapError, nuclear normalization, densityChangeL1, site RMS radii and both sets of band edges.
