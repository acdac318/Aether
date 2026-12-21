# Ice structures and reference utilities

The generator returns coordinates and network topology. Opening a structure never submits it to a calculator. No ice energy, speed, isotope effect, order preference or free energy was measured here.

## Coordinates

Run the following command from the Aether directory or call the Python entry point. The output lists oxygen atoms first and then one unwrapped hydrogen pair per oxygen. Coordinates and row lattice vectors are in Å. One-based indices in sites refer to those hydrogen atoms. A hydrogen can be outside the reference cell so the molecular geometry remains intact.

    echo '{"kind":"iceRules","phase":"Ic","index":0}' | python bridge/ice_rules.py

The JSON keys a and oh default to 6.35 and 0.98 Å. The first is a **cubic-equivalent** lattice parameter for every phase. The common nearest O–O distance is √3 a/4. The oxygen network and molecular angles are ideal tetrahedra. Input structures are starting points with no temperature or pressure information.

| Phase | Generator | Limits |
|---|---|---|
| Ic | Conventional cubic cell with eight waters. Integer translations to each oxygen and signed axis permutations give 192 allowed operations. | Index 0–3 selects a symmetry representative. |
| Ih | Four waters in an ideal hexagonal AB cell. | A seed selects a cycle decomposition. |
| XI | Eight waters in a polar orthorhombic cell. | Ideal Cmc2₁ ordering, without measured lattice distortions. |
| Isd | Periodic mixed cubic and hexagonal stacking. Default ABCB gives eight waters. | Supply stack as a cyclic A/B/C sequence of up to 128 layers. Each layer has two waters. |

An eight-water conventional cubic cell is a periodic K₄,₄ oxygen graph. Enumerating all 4×4 donor matrices with row and column sums of two gives 90 assignments. Reducing the actual directed bonds under the cell symmetry gives multiplicities **12, 48, 24 and 6**. Each class includes the complete list of donor and acceptor oxygen indices. Index order follows the squared magnitude of the net geometric bond vector and then the orbit size. It conveys no energy ranking. These four classes apply to this particular cell, not to arbitrary eight-water cells. Compare [Proton disorder in cubic ice](https://doi.org/10.1063/1.4929468) and the [supplement on alternative supercells](https://journals.aps.org/prx/supplemental/10.1103/PhysRevX.5.021033/supplementary_final.pdf).

For XI the symmetry test checks the mirror, glide and centering operation independently on oxygen and hydrogen sites. Compare [the diffraction and DFT study](https://doi.org/10.1016/j.chemphys.2024.112200). For Ih and Isd the generator tracks each periodic link separately when a pair of atoms has multiple images. Assigning directed cycles enforces two donors and two acceptors per oxygen. A seeded sample need not be apolar or uniformly distributed.

## GenIce2 import

[GenIce2](https://github.com/genice-dev/GenIce2) is an optional external structure generator. Supply its atomistic GRO output as text. No external program runs on import.

    import runpy
    from pathlib import Path
    ice = runpy.run_path("bridge/ice_rules.py")
    structure = ice["calculate"]({"kind": "iceRules", "gro": Path("input.gro").read_text()})

The reader supports standard fixed-column O H H ordering, with optional M, VS or LP virtual sites omitted. Oxygen and hydrogen positions are converted from nm to Å. Wrapped molecular bonds are rejoined. The reader accepts standard three- and nine-component cells, normalizes deuterium labels to H and checks bond lengths. The caller must establish the phase, donor topology and isotope identities. The importer was checked with synthetic GRO text. No GenIce2 installation or generated ice simulation was needed.

## Rigid water and supplied ensemble averages

The separate Python module bridge/water_models.py exposes rigid [TIP4P/Ice](https://doi.org/10.1063/1.1931662) and [TIP4P/2005](https://doi.org/10.1063/1.2121687) reference energies. The corresponding charge, Lennard–Jones and geometry parameters are listed in [the parameter comparison](https://doi.org/10.1021/acs.jctc.8b01115). Both models require 0.9572 Å O–H bonds and 104.52° H–O–H angles. The energy function rejects an incompatible geometry. Use rigidify explicitly to project a copy while holding the oxygen, water plane and bisector fixed. Projection changes the original coordinates.

    water = runpy.run_path("bridge/water_models.py")
    raw = water["waters_from_geometry"](structure)
    projected = water["rigidify"](raw)

For a small unwrapped N×3×3 array of O,H,H coordinates, call energy(projected, cell=cell, model="TIP4P/Ice") from the module. Omitting the cell gives the isolated pair sum. Periodic electrostatics use conducting-boundary 3D Ewald with intramolecular terms removed, real-space cutoff 16 Å, reciprocal cutoff 4.3 Å⁻¹ and splitting parameter 0.35 Å⁻¹. Oxygen Lennard–Jones interactions use a 12 Å cutoff without shift or tail. Check both cutoff errors independently. This reference supports up to 64 molecules and calculates energies only.

The function integrate(grid, means, covariance=None) integrates supplied ensemble averages of ∂U/∂λ from 0 to 1. For coordinate="mass" provide increasing positive masses and total kinetic energies K of the changing sites. The function integrates −⟨K⟩ d ln(M) for a common mass scaling. For **unconstrained** degrees of freedom only, passing both sites and temperature subtracts 3RT/2 per substituted atom before integration. This subtraction is inappropriate for rigid water. The returned units are kJ/mol of simulation cells. Normalize by the number of waters before comparing differently sized cells.

The optional covariance must describe the estimated window means, incorporating sampling correlations. The reported standard error is √(wᵀ C w) for trapezoidal weights w. With an odd number of at least five windows the result also reports the difference from retaining every second window. Neither quantity establishes equilibration, sampling adequacy or absolute free energies. This module does not generate path-integral trajectories.

## Periodic NEO with sixteen quantum nuclei

The periodicNEO resource preflight estimates memory from atom and quantum site counts, basis, FFT and k mesh. See [periodic NEO](periodic-neo.md) and local NEO for measured examples. The selected sites are calculated together as H and then together as D. The existing localized nuclear product approximation still omits exchange and entanglement between nuclei.

With radialMode set to auto, a large radial calculation factors each finite-width correction into a site phase, the ionic potential and a Gaussian-pair function of |G|². Only exactly equal floating-point squared frequencies share values. Large tables are split into blocks. The forward projection uses one density transform and the reverse projection uses one potential transform. The two operations remain adjoint on the original mesh. The Γ-only CPU path uses real FP64 when imaginary parts are below 10⁻¹². Explicit stream selects this treatment. Explicit dense keeps the earlier site × primitive pair × grid representation. Angular nuclear orbitals require dense fields.

**Non-ice regression** used eight synthetic H₂ pairs in a 4.8 Å cubic cell, with 0.75 Å bonds, 16 quantum sites, Γ only, GTH-SZV, a 71³ FFT grid, no EPC, one CPU thread, 3,072 MiB budget and SCF tolerance 10⁻⁹ Ha. The dense correction occupied 1,282,753,024 bytes. The factorized radial table occupied 1,048,992 bytes plus site factors, index arrays and work buffers. These sizes describe individual arrays, not peak resident memory.

| Local run | Dense | Streamed | Speed ratio |
|---|---:|---:|---:|
| Explicit selections | 63.857 s | 12.773 s | 5.00× |
| Dense versus auto | 45.634 s | 7.497 s | 6.09× |

The first pair agreed within 5.33 × 10⁻¹⁵ Ha on the three energies and 9.77 × 10⁻¹² meV on the D−H gap shift. The settings intentionally exercise the implementation. This artificial H₂ cell gives no estimate of attainable accuracy or timing for ice.

    python tests/ice_rules_test.py
    python tests/periodic_many_test.py

Set AETHER_H16=1 for the synthetic 16-site comparison. Ice tests check structures only. Water energy controls use a separate isolated molecule and arbitrary gas dimer coordinates, including a periodic-image consistency check. Thermodynamic integration tests use analytic functions.
