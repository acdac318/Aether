# Wannier electron–phonon spectra

Aether interpolates a 3D insulating Wannier Hamiltonian, harmonic forces and co-moving hopping derivatives, then evaluates a diagonal nonadiabatic retarded Fan–Migdal self-energy for one band at a chosen k. This calculation needs supplied parameters. The [example](../source/examples/wannier-eph.json) is a synthetic polar two-band model and has no material assignment.

```powershell
Get-Content examples/wannier-eph.json -Raw | python -I -B -X utf8 bridge/wannier_eph.py > spectrum.json
python -I -B -X utf8 tests/wannier_eph_test.py
```

## Input conventions

Use `kind="wannierEph"`. All integer atom, band and orbital labels start at 1. Keep consistent cell, origin, Wannier gauge and phase conventions across input files.

- `hrText` contains the complete inline Wannier90 hr.dat in eV. The parser divides each block by its supplied degeneracy and checks Hermitian partners. Use the periodic gauge without wsvec pair translations. Supply `occupied`, the number of filled bands, `band` and `kPoint` in fractional reciprocal coordinates. `kMesh` is the number of points per axis on a uniform Γ-centered grid for estimating the sampled gap and fixed midgap chemical potential.
- `latticeA` gives the three primitive direct lattice rows in Å, `fractional` the atomic positions, and `massesU` the masses. Each `forceConstants` entry contains [atom i, atom j, cell R, 3×3 IFC in eV/Å²]. Blocks relate i in cell 0 to j in R. Include both transpose partners. The Fourier phase is exp(2πi q·R).
- Each `derivatives` entry gives [atom, R, S, m, n, real xyz, imaginary xyz]. This is the derivative of ⟨0,m|H|R,n⟩ with respect to the atom in cell S, in eV/Å. Include translation weights before import. Fourier phases use k·R + q·S. Hermitian partners exchange m and n and use −R, S−R. A uniform translation of all atoms must leave the co-moving Hamiltonian unchanged.
- Omit `polar` for nonpolar models. For polar crystals supply `born` in units of e (polarization rows, displacement columns), a symmetric positive electronic `epsilonInf`, `centers` in fractional coordinates for all Wannier orbitals, `cutoffAInv` in inverse Å and `shortRangeModel="g0-taper-v1"`. Use short-range IFCs and derivatives with this exact polar term removed. Mixing with total polar data double counts the interaction. The code checks charge neutrality and the acoustic sum rule. `direction` is Cartesian and sets the q→0 limit.
- `temperatureK`, `broadeningEV`, `spanEV` (half-window) and odd `points` set the spectrum. `qMesh` is an even midpoint grid per axis. Each `refinement` level subdivides the eight cells adjoining Γ into eight smaller cells each. The total integration weight remains one and no midpoint coincides with the 1/q singularity.

## Physics and diagnostics

The polar kernel is 4πe²/(Ω q·ε∞·q) in electrostatic units multiplied by max(0, 1−|q|²/qc²)². With Cartesian q and bκ = exp(iq·τκ) q·Zκ, it adds the outer product b b† times this kernel to the IFCs. The electronic term uses i b* times the kernel and exp(iq·center) in the diagonal Wannier basis. This captures the bulk dipole head with point Wannier centers. It omits G≠0 tails, quadrupoles and 2D electrostatics. For the more general theory see [Verdi and Giustino](https://doi.org/10.1103/PhysRevLett.115.176401).

The solver rotates the derivative to the k+q final bands, includes the mass-weighted zero-point amplitude of every mode and sums the poles ε(k+q)±ℏω with weights 1−f+n and f+n. A positive retarded imaginary offset η regularizes the denominators. The displayed spectral function uses −Im[1/(E−ε+iη−Σ(E))]/π. The width is −2 Im Σ evaluated at the bare state. The [EPW theory guide](https://docs.epw-code.org/Theory.html) explains the underlying approximation. No Debye–Waller contribution, degenerate-state matrix treatment or Boltzmann mobility is included. The table groups modes by sorted frequency at each q, so crossings can change branch identity.

Six tests check the anisotropic analytic LO limit, 1/q² coupling strength, a closed-form Einstein oscillator self-energy, quadrature, spectral sign, mode sum and invalid inputs. In a one-thread local run, the default model used 13,824 k and 1,896 q points and gave −66.98 meV. With kMesh 48, qMesh 32 and refinement 5 it used 110,592 k and 33,048 q points in 3.23 s and gave −70.99 meV. Halving η changed the latter shift to −97.26 meV. This is a numerical exercise with unresolved broadening dependence.
