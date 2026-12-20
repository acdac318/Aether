# Two-site DMRG

The local finite-system solver uses a matrix product state (MPS) and an open-boundary matrix product operator (MPO). A full sweep optimizes each adjacent pair first to the right, then to the left. Effective local Hamiltonians use dense diagonalization for up to 64 available states, and a matrix-free Lanczos solve above that threshold. Block singular value decompositions enforce particle number and spin projection while truncating each bond. Zero-weight symmetry channels may remain within the bond cap to allow exploration in later sweeps. See the [two-site DMRG overview](https://itensor.org/docs.cgi?page=tutorials%2FDMRG).

## Run

```powershell
Get-Content examples/dmrg.json -Raw | python -I -B -X utf8 bridge/dmrg.py > result.json
python -I -B -X utf8 tests/dmrg_test.py
```

NumPy and SciPy suffice for Heisenberg chains and supplied-integral or Hubbard calculations with `exactCheck=false`. Molecular calculations and independent fermionic exact checks also require PySCF. The JSON input uses `kind="dmrg"`.

| model | Input |
| --- | --- |
| molecule | Cartesian atoms with el,x,y,z in Å, charge, basis, activeElectrons and activeOrbitals. A closed-shell RHF reference supplies a contiguous set of 2–8 canonical orbitals. Use sto-3g, 3-21g, 6-31g, cc-pvdz or def2-svp. Maximum 24 atoms and 100 AOs. |
| integrals | Real orthonormal spatial-orbital h1 and eri arrays of shape n² and n⁴ with n=2–8. Required electrons and optional twiceSz and coreEnergyHa. Supply a symmetric h1 and eightfold real ERI symmetry. |
| hubbard | Open chain with 2–64 sites, hopping t (default 1), onsite repulsion U (4), electrons (one per site by default) and twiceSz. Nearest-neighbor hopping enters with coefficient −t in each direction and spin channel. |
| heisenberg | Open spin-½ chain with 2–128 sites, exchange J (default 1) and number of up spins (default floor of half the sites). The Hamiltonian is J times the sum over adjacent spin dot products. |

Use hartree for every energy parameter, including chain couplings. For fermions, twiceSz is Nα−Nβ and defaults to 0 for even populations or 1 for odd populations. Results identify a spin projection, without imposing a total-spin eigenvalue.

The electronic Hamiltonian uses chemists’ integrals (ij|kl) multiplying ½ Σστ a†ᵢσ a†ₖτ aₗτ aⱼσ. Site order is empty, alpha, beta, doubly occupied. The molecular route obtains active integrals and a constant core plus nuclear energy from [PySCF CASCI](https://pyscf.org/pyscf_api_docs/pyscf.mcscf.html). Aether converts Jordan–Wigner operator strings to an MPO using successive operator SVDs with relative numerical cutoff 2×10⁻¹⁴. Orbital optimization, active-space selection and external dynamic correlation are separate tasks.

## Interpret the checks

- `bondDimensions` gives 1–10 strictly increasing caps in 1–128. `sweeps` is the number of round trips **per cap** (default 2). The chart shows energies of the truncated state after each round trip. Truncation permits small upward fluctuations.
- `toleranceHa` (1e-8), `localTolerance` (1e-11) and `discardedTolerance` (1e-9) control the final energy-change check, Lanczos tolerance and maximum single-bond discarded squared norm. The final sweep must also have maximum local residual ≤ max(toleranceHa,1e-9) and, when available, absolute reference error ≤ toleranceHa. Discarded weight is a diagnostic rather than an energy-error bound.
- `exactCheck` defaults to true. For up to 8 spatial orbitals and 2,500 determinants the comparison uses PySCF FCI with the same integrals. Spin sectors with up to 16,000 states use independent sparse exact diagonalization. `errorHa` is DMRG minus reference. A null reference means no independent comparison. A plateau can be a local solution.
- `memoryMB` estimates major working arrays and `maxSeconds` is checked between numerical operations. The defaults are 1,024 MiB and 180 s. These are cooperative limits. `cores` sets PySCF OpenMP threads. The standalone script starts BLAS in single-thread mode. Long chains and high caps may exceed resources.

## Local validation

On the [linear H₄ example](../source/examples/dmrg.json) with 1.4 Å spacing and STO-3G, final energies for caps 2, 4, 8 and 16 were −1.94186467, −2.01343762, −2.02824420 and −2.02907049 Ha. Agreement with the 36-determinant FCI reference was within 10⁻¹² Ha. Linear H₆ at the same spacing with CAS(6,6), limits 8, 16, 32, 64 and two sweeps each gave −3.04460024409 Ha, within 10⁻¹² Ha of 400-determinant FCI. These checks isolate solver error for shared finite Hamiltonians.

An open half-filled six-site Hubbard chain (t=1, U=4) reached −3.09256531951 Ha at cap 64. The 12-site Heisenberg chain reached −5.14209063284 Ha at cap 32, within 1.6×10⁻¹² Ha of sparse diagonalization. The 64-site Heisenberg run with caps 4, 8, 16 and 32 remained unconverged after eight sweeps (last change 1.22×10⁻⁶ Ha, discarded weight 1.61×10⁻⁷). A separate 64-site schedule extending to cap 96 exceeded the 180-second local budget.
