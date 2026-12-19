# Crystal optics on a uniform k mesh

Aether builds a zero-momentum singlet Bethe–Salpeter Hamiltonian in the static Tamm–Dancoff approximation (BSE-TDA). It couples transitions at different k points. It also computes an independent-transition response for the same polarization, orbitals, diagonal energies, volume and broadening. This makes the effect of the electron–hole kernel visible in one calculation.

## First run

From the Kit directory in PowerShell, use a Python environment containing NumPy and PySCF. Windows Complete includes one at `runtime/python/python.exe`. The bridge reads one JSON job from standard input.

```powershell
Get-Content examples/optical-bulk.json -Raw | python -I -B -X utf8 bridge/optical_bulk.py > hydrogen.json
Get-Content examples/optical-diamond.json -Raw | python -I -B -X utf8 bridge/optical_bulk.py > carbon.json
```

The Python entry point `calculate(job)` returns a JSON-compatible dictionary. In a source checkout this example compares two polarizations without rerunning the electronic calculation.

```python
import json
from pathlib import Path
from bridge.optical_bulk import calculate

job = json.loads(Path("examples/optical-bulk.json").read_text())
parallel = calculate(job)
transverse = calculate(dict(kind="opticalBulk", kernel=parallel["kernel"],
                            polarization=[1, 0, 0], widthEV=0.15,
                            energyRangeEV=[0, 35], samples=351))
print(parallel["brightExcitonEV"], transverse["brightExcitonEV"])
```

The first job uses a 4 Å cubic cell containing an H₂ molecule aligned along z. Switch to the second example to run a three-k-point diamond test with 48 transitions. The example meshes are too coarse for predictive work.

## Scan the polarization of light

The Python function `sweep(kernel, conditions)` validates and diagonalizes a saved transition kernel once. It yields one standard report per condition in input order. For an installed Research package, import `sweep` from `aether_research.optical_bulk`.

```python
import json
import math
from pathlib import Path
from bridge.optical_bulk import sweep

saved = json.loads(Path("carbon.json").read_bytes())
angles = range(0, 180, 5)
controls = (dict(polarization=[math.sin(t), 0, math.cos(t)],
                 widthEV=0.15, energyRangeEV=[0, 35], samples=2048)
            for t in map(math.radians, angles))
for angle, report in zip(angles, sweep(saved["kernel"], controls)):
    print(angle, report["brightExcitonEV"], max(report["spectrum"]["absorptionCm"]))
```

The field rotates from z toward x. The excitation energies stay fixed while the oscillator strengths and visible peaks can change. You can also vary the line width and energy grid. A change to the material, electronic method or k mesh requires a new kernel. The first report includes setup time. Each subsequent report times its own projection and spectrum. To compare all numerical fields and measure the complete sweep, run `python tests/optical_sweep_benchmark.py carbon.json` in a source checkout.

## Input

| Field | Meaning |
| --- | --- |
| `kind` | `opticalBulk` |
| `bands` | [Crystal cell and solver parameters](bands.md). Specify `atoms`, `cell` and an integer `mesh`. Use LDA/VWN or PBE. Omit paths, path steps, projections and `integration`. The optics worker constructs a Gaussian density-fitted restricted Kohn–Sham reference. |
| `quasiparticles` | `ks` by default. `gw` requests nonlinear diagonal one-shot G₀W₀ by contour deformation at all sampled points. |
| `nw` | GW only. Use 16–256 imaginary-frequency points. Default 64. |
| `scissorEV` | KS only. Rigid shift of the empty levels in eV. Default zero. This changes the diagonal transition gaps. The screening and dipoles retain their KS values. |
| `occupiedWindow`, `emptyWindow` | Numbers of bands directly below and above the reference filling, taken at every k. Defaults retain all bands. Screening always uses the complete finite basis. |
| `polarization` | Cartesian electric-field vector. The worker normalizes it. Default [0,0,1]. |
| `energyRangeEV`, `samples` | Closed photon-energy interval and number of points, default [0,35] and 351. Use 2–2048 points. |
| `widthEV` | Positive Lorentzian half width at half maximum. Default 0.15 eV. Refine the spectral step well below this width. |
| `includeKernel` | False by default. Set true to export a replayable kernel for up to 48 transitions. |
| `kernel` | Alternative to the automatic input. Provide the orthonormal transition representation described below. No cell or electronic solver options accompany it. |

The automated route accepts up to 64 k points for KS and eight for G₀W₀. It checks for a positive insulating gap and the same closed-shell occupation at every k. Current size limits are 12 atoms, 32 AOs, 1024 active transitions and an estimated 2 GiB ceiling for the three-index integral storage. Individual jobs must also satisfy the grid and estimated memory bounds. Native calls can run across a deadline. Resource estimates do not reserve RAM or scratch space.

## Results

- `lowestExcitonEV` is the smallest eigenvalue of the projected Hamiltonian. `brightExcitonEV` is the first state with projected oscillator strength above 10⁻⁸, or null if no state passes. The threshold is a numerical convention.
- `minTransitionEV` is the smallest included vertical transition energy. `redshiftEV` subtracts the lowest excitation from that energy. A positive redshift alone does not establish a bound exciton. The indirect gap can be smaller.
- `states` lists all eigenenergies, directional oscillator strengths, and the leading transition index, label and weight for each state. Bands and k points in labels start at one. Degenerate eigenvectors can rotate. Sum the strengths across such a manifold when comparing runs.
- `spectrum.energyEV` indexes `epsilon1`, `epsilon2` and `absorptionCm` in cm⁻¹. The three arrays with names beginning `independent` give the corresponding response before the kernel is applied. Dielectric components are dimensionless. The absorption formula assumes a scalar optical channel. In an anisotropic crystal a projection along an arbitrary direction need not describe a propagating eigenmode.
- `maxResidualEV` measures the largest eigenpair residual. `converged` records numerical success for the selected discretization. Establish convergence against independent refinements of cell, k mesh, basis, electronic precision, transition window, GW quadrature and screening before interpreting energies or intensities.

## Conventions and imported kernels

In the orthonormal transition basis |c k⟩⟨v k|, the singlet Hamiltonian is H = diag(Δ) − D + 2X. For N equally weighted k points, the automated solver groups density-fitted three-index factors L by the momentum transfer q between k and k′. For each q the auxiliary dielectric matrix is I + (2/N) Σ LL† / |ΔKS|. The sum includes both occupied-to-empty and empty-to-occupied pairs at this transfer. The screened direct block uses L(vk,v′k′)† ε(q)⁻¹ L(ck,c′k′) / N. Exchange uses L(vk,ck)† L(v′k′,c′k′) / N. At Γ with real orbitals the two screening orientations produce the familiar factor of four. See [ABINIT's BSE formalism](https://docs.abinit.org/theory/bse/) and the [BerkeleyGW explanation of optical electron–hole coupling](https://berkeleygw.org/documentation/tutorial/tutorial-bethe-salpeter-equation/).

Imported kernels contain `gapsEV`, positive diagonal energy differences, and Hermitian `directEV` and `exchangeEV` matrices in eV before the leading minus sign and the factor of two. Both kernels already include k weights. Optional imaginary parts use `directImagEV` and `exchangeImagEV`. Provide `volumeA3` for one primitive or simulation cell, `nKPoints` and one Cartesian `dipolesBohr` row per transition. The latter is ⟨v k|r|c k⟩, without k weights or a spin factor. Use `dipolesImagBohr` for imaginary parts. All arrays must use the same Bloch phases and ordering. The number of transitions must be an integer multiple of the number of k points. Unique string `labels` are optional.

The automated calculation converts KS velocity matrix elements to length units using the KS gaps. It includes the nonlocal GTH commutator when present, as in [PySCF's periodic velocity operator](https://pyscf.org/_modules/pyscf/pbc/tdscf/rhf.html). For each eigenvector A, the optical amplitude is √(2/N) Σ Aᵢ dᵢ along the normalized polarization. The corresponding oscillator strength f is twice the excitation energy times the squared amplitude in atomic units. In the same units the spectral model evaluates ε(ω) = 1 + (4π/V) Σ f / [E² − (ω + iη)²]. The mirrored poles enforce the real-response symmetry. The underlying TDA Hamiltonian omits coupling to de-excitations. Absorption is 2E Im√ε / (ℏc) using photon energy in eV and ℏc in eV cm. The model omits phonon-assisted absorption, free carriers, spin–orbit coupling, dynamic electron–hole screening and long-wavelength head/wing corrections.

## Verification

Run `python -I -B -X utf8 tests/optical_bulk_test.py -v`. The suite covers an analytic pole, dark polarization, a 100-point repeated-transition sum, complex phase invariance, momentum closure, invalid inputs, consistency with the separate Γ implementation, two-point G₀W₀ with kernel replay and a twelve-point KS run.

| Local CPU check with PySCF 2.15.1 | Minimum included direct gap (eV) | Lowest singlet (eV) | First bright z state (eV) |
| --- | ---: | ---: | ---: |
| H₂ 2×1×1 G₀W₀, 24 frequencies | 23.969596 | 21.633571 | 21.633571 |
| H₂ 3×2×2 KS | 15.015857 | 11.536276 | 11.536276 |
| H₂ 4×4×4 KS | 15.015308 | 10.215524 | 10.215524 |
| Diamond 3×1×1 KS | 6.160256 | 4.939647 | 5.570489 |

The H₂ KS excitations differed by over 1 eV across these two meshes. The difference warns against interpreting either value as a converged bulk prediction. For diamond a trial with electronic precision 10⁻⁵ produced a direct-kernel Hermiticity error of 6.6 × 10⁻⁷ eV. The worker rejected that calculation. The recorded result uses 10⁻⁷ precision with the original 10⁻⁷ eV Hermiticity threshold. The low-cost examples establish numerical paths and internal consistency. Validation against converged independent optical calculations is still needed.
