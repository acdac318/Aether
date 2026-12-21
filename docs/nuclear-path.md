# Equilibrium isotope sampling

Run `python bridge/materials_study.py < examples/nuclear-path.json` or pass the JSON object to `aether_research.crystal_study`. Choose **Isotope effects · PCET** to open the anharmonic example. The example asks how replacing hydrogen with deuterium changes the distribution along one coordinate.

`potentialEV` gives coefficients from constant to fourth order, with x in Å and V in eV. `massesU` lists effective masses. Check the coordinate metric before applying a one-dimensional model to proton transfer.

The sampler vectorizes beads and independent replicas. Each step applies a force half kick, a normal-mode Langevin thermostat, exact free ring-polymer propagation and a second half kick. The zero mode has its own friction time. The centroid virial estimator gives the thermal energy. Independent replicas estimate sampling variability. The histogram is compared with a direct finite difference solution on the same potential, using 600 and 1201 interior points with Dirichlet walls. Up to 80 thermal states are retained with a final population check.

The supplied symmetric double well uses 32 beads, 16 replicas, 1,400 burn-in steps and 8,000 production steps of 0.15 fs at 300 K. One run gave H 69.38 meV versus 68.94 on the grid and D 54.75 versus 54.93. For exactly even potentials the plotted density uses reflection averaging. Inspect `rawTotalVariation` as well as `totalVariation`. In the H example the former was about 0.154 and the latter about 0.012. Symmetry can hide trapping in one well.

Repeat at more beads, a shorter step, larger box, different seeds and longer runs. Completion only means the trajectory ended. This estimates equilibrium properties for a supplied potential. Do not infer a real-time reaction rate, a bulk band gap or the dynamics of a protein from these trajectories.
