# Crystal band calculations

The default `integration` is `"fft"`. For LDA mesh sampling with `"path":[]`, set `"integration":"multigrid"` in the input to use PySCF multigrid numerical integration. Mesh eigenvalues, DOS and PDOS are available. Use FFT for path samples.

### Fixed-cell orbital reuse

After SCF, the path calculation builds the converged density matrix once. For FFT LDA/VWN and PBE it starts a fresh orbital cache for the path. When the memory budget covers the additional complex arrays, derivative buffers and cache, Aether evaluates up to 16 path points per call. This avoids rebuilding the mesh contribution for short batches. The resource plan reports the block size as `pathBatch`. All requested points still undergo diagonalization and any requested projection.

For LDA/VWN and PBE on the FFT grid, the band and frozen-phonon workers reuse periodic atomic orbital values and first derivatives within one fixed cell. The key includes the derivative, the ordered k points, the actual grid coordinates and the image screening mask. Each caller receives independent arrays. Every SCF iteration still updates the electron density, potential and orbitals. Moving an atom starts a separate cache. The worker discards the cache on exit, including on failure.

Stored keys and arrays are limited to one eighth of the memory setting, at most 96 MiB. The band solver also limits them to the estimated spare memory. Oversized blocks bypass storage. The workers return JSON and skip writing intermediate SCF checkpoints to a temporary HDF5 file. Set `AETHER_PBC_AO_CACHE=0` to repeat the calculation with direct AO evaluations.

### Larger cells

For a neutral closed-shell supercell, try `"integration":"pair-grid"`, `"mesh":[1,1,1]`, `"path":[]` and `"pdos":false` with PBE or LDA/VWN. This explicitly selects PySCF MultiGridNumInt2 to accumulate the density from Gaussian basis pairs. It also integrates the long-range local potential on that grid. It avoids reserving a full complex orbital array on every grid point. A Γ sample alone can miss the band extrema. Cross-check a smaller cell with FFT at the same precision and converge the mesh separately. A gap at Γ alone cannot classify a global transition as direct.

Use the installed orbital and pseudopotential libraries for a preflight. Run this from Aether with Python. No SCF starts.

~~~python
import json
from pathlib import Path
from bridge.bands import estimate

job = json.loads(Path("examples/diamond-bands.json").read_text())
print(estimate(job))
~~~

The 125-carbon preflight in the band test uses a cubic 10 Å cell and 2 Å spacing. PySCF 2.15.1 resolved GTH-SZV/GTH-PADE with precision 10⁻⁵ to 500 AOs and a 149³ grid. The one-thread working estimates were 83,748 MiB for FFT and 1,378 MiB for pair-grid. These are storage estimates. No 125-atom SCF was attempted.

In the small diamond example above with Γ only, an empty path and one thread, the calculated LDA/VWN gaps were 6.004729 eV for FFT and 5.991623 eV for pair-grid. The 13.1 meV difference warrants explicit convergence tests before use. The integration routes are kept separate.

The estimate includes simultaneous operators, eigensolver and DIIS storage, method-dependent grid workspace, worker buffers, a reserve and a separate output-size test. The solver stops before SCF if this estimate exceeds the declared budget. It chooses the path sampling block size from remaining memory and records the plan in `resources`. Native libraries and platform-specific allocations can differ. The estimate does not enforce an operating system memory limit or certify feasibility of a given MOF. The Python solver reserves working space for the projected data. Front-end transport and file-size limits can still apply. Inputs that exceed the budget must be revised explicitly. No k points, projections or basis functions are silently removed.

In Calculate → Crystal band gap enter a crystal name, choose a suggested structure, use the current 3D cell or import a saved configuration. Names outside the templates require explicit coordinates. Fractional coordinates convert to Cartesian coordinates before the calculation. The field below the mesh contains the real-space cell and atom positions (Å), fractional reciprocal path and solver controls. Inspect the full input before execution. For known XC presets the editor shows its suggested GTH family. Review the pseudopotential explicitly for custom XC expressions. Save input in the offline web version. A paired desktop session can run the solver. Import its JSON to view bands, total DOS, atom-projected DOS and three-dimensional Fermi contours. Use the Kit crystal helper to expand symmetry before loading a non-P1 CIF.

DOS uses both spins with equal k weights and 0.12 eV Gaussian width. Each site's Löwdin weights are integrated on the regular mesh. Lines on the high-symmetry path are excluded. Fermi surfaces use periodic tetrahedral interpolation in a reciprocal parallelepiped at the estimated filling level. A gapped mesh has no such surface. Use a denser mesh and an appropriate occupation model for metals.

Mass estimates use centered finite differences of sorted band energies along fractional reciprocal coordinates, transformed to Cartesian curvature with the real cell. Reported x/y/z components are directional inverse curvatures in units of electron mass. The tool withholds estimates for a path-only lower gap, a metal, degeneracy at the edge, or fewer than three samples per direction. Band crossings near the edge, coarse sampling and nonparabolic dispersion can invalidate the result. Inspect the tensor in JSON and compare several meshes.

Aether runs periodic restricted Kohn–Sham DFT on the local CPU with PySCF. Use a neutral, three-dimensional, nonmagnetic crystal with an even number of valence electrons. A primitive cell keeps the cost down. The standalone worker needs a Python environment with NumPy and periodic PySCF. The Desktop bridge supplies that environment when available.

## First study

Try [diamond-bands.json](../source/examples/diamond-bands.json). This two-carbon primitive cell has cubic lattice parameter 3.567 Å. It uses a Γ-centered 2 × 2 × 2 mesh for the density and nine additional samples along L–Γ–X for the plot. The compact settings make a reproducible installation check.

```sh
python -I -B -X utf8 bridge/bands.py < examples/diamond-bands.json > diamond-result.json
```

In PowerShell 7 from the checkout's source directory with your PySCF environment activated, use

```powershell
Get-Content examples/diamond-bands.json -Raw |
  python -I -B -X utf8 bridge/bands.py |
  Set-Content diamond-result.json -Encoding utf8
```

The Python entry point `calculate(job)` accepts the same object. The CLI writes one JSON result to stdout. On failure it emits an error object, writes a diagnostic to stderr and exits with status 1. No network service or queued job is used.

## Change the model

| Field | Meaning |
| --- | --- |
| `cell` | Three right-handed lattice vectors as rows, in Å. Use a positive volume of at least 1 Å³ and a perpendicular height of at least 0.95 Å. |
| `atoms` | A nonempty array of objects with `el`, `x`, `y`, `z`. Cartesian Å coordinates. A fractional position f converts as f × cell. Avoid repeated sites at opposite faces. |
| `mesh` | Three Γ-centered integration counts, positive integers subject to the memory budget. |
| `path`, `pathSteps` | Optional array of vertices `{"label":"Γ","k":[0,0,0]}` in fractional reciprocal coordinates. Each consecutive pair gets this many intervals, default 4. Memory and output-size checks also apply. Select vertices for your lattice. |
| `xc`, `pseudo` | `lda,vwn` with `gth-pade` by default. For `pbe` or `hse06` select `gth-pbe`. The FFT route also accepts LibXC LDA, GGA and meta-GGA expressions and hybrids, subject to engine support. The [LibXC expression rules](https://pyscf.org/user/dft.html) specify how exchange and correlation combine. The available elements depend on the PySCF libraries. |
| `basis` | Registered PySCF GTH bases, including `gth-szv`, `gth-dzvp`, `gth-tzv2p` and available MOLOPT families.. The small basis is a first check. |
| `pdos` | Defaults to true for per-atom projections. Turn it off to reduce the response size. |
| `precision` | Cell precision between 1e-10 and 1e-4. Default 1e-5. This controls numerical settings including the FFT grid. |
| `cores`, `memoryMB`, `maxCycles`, `maxSeconds` | Defaults 2, 1024, 40, 600. PySCF memory is a target. Large FFT grids and projection tables are checked separately. The direct Python timeout is checked between SCF cycles and path batches. Desktop enforces a process deadline. |

The implementation uses PySCF FFT density fitting. See [PySCF periodic SCF, exact exchange and band calculations](https://pyscf.org/user/pbc/scf.html) for the numerical approximations. The path is sampled non-self-consistently at the converged density. HSE06 is a screened hybrid. Check hybrid band energies and exchange convergence separately, especially when comparing off-mesh points. Spin polarization, spin–orbit coupling, finite-temperature smearing and structural relaxation are outside this worker.

## Interpret the result

- `energyHa` is the SCF energy per input cell in hartree. `points` are the equally weighted mesh samples for the density and DOS. `path` contains the separate line samples with cumulative `distance` in Å⁻¹. Keep those out of DOS sums.
- Each `energiesEV` array is ordered from lowest to highest at that k point. `weights[band][atom]` sums to one per band. These basis-dependent atomic fractions use the squared amplitudes of S(k)¹ᐟ² C(k) in the symmetrically orthogonalized AO basis. Include a spin factor of two for a spin-summed DOS. Occupations already count both spins.
- `fermiEV` is the midpoint between highest occupied and lowest unoccupied energies on the SCF mesh. This finite-grid convention can be inaccurate for metals. The absolute energy zero can vary across cells and methods.
- `edgeIndex` is the zero-based first empty band at insulating filling. The worker compares bands just below and above this index across mesh and path. `signedGapEV` equals minimum conduction energy minus maximum valence energy. `gapEV` clips negative overlap to zero. `directGapEV` is the smallest vertical separation at a single sampled k. `meshGapEV` uses only the SCF mesh. An indirect classification requires a gap larger than 0.1 meV and a direct gap at least 0.1 meV greater. A `metallic` flag marks overlap or near closure and requires further checks.
- Improve the mesh first, then test the basis, grid precision and functional. The plotted path can miss extrema. A Kohn–Sham gap alone cannot establish an optical absorption threshold or a quasiparticle gap.

## Local verification

In PySCF 2.15.1, the example converged in three cycles to −11.24083410 Ha per cell. The mesh gave 6.22560055 eV. Including the path lowered the sampled gap to 6.13129256 eV from Γ to (0.25, 0, 0.25), with a 6.22560054 eV minimum direct transition. This illustrates how sampling alone can change a classification.

A separate Γ-only smoke test with the same geometry, `xc="hse06"`, `pseudo="gth-pbe"`, `precision=1e-4`, `mesh=[1,1,1]` and `path=[]` converged in two cycles to −10.21721870 Ha with a Γ gap of 9.67912391 eV. These coarse checks establish execution and output conventions only. For a method comparison keep mesh, geometry, grid precision and basis consistent and document the pseudopotential choice.

Run `python -I -B tests/bands_test.py -v` with the environment variable `AETHER_BANDS_SMOKE=1` to include the diamond SCF, path and projection assertions.
