# Fine grids for finite-bath H/D transfer

[Build the optional observation library](observation-speed-123.md) with the same Python installation that runs the calculation. Use the original [HBQ input](../source/examples/hbq-transfer.json) to compare grids. For a short check, start in the source directory.

```python
import json
from pathlib import Path
from bridge.observation_esipt import compute

job = json.loads(Path("examples/hbq-transfer.json").read_text(encoding="utf-8"))
job["cores"] = 4
for grid in (127, 255, 511):
    job["settings"]["grid"] = grid
    result = compute(job)
    for isotope in ("H", "D"):
        trace = result[isotope]
        print(grid, isotope, trace["transfer63Fs"], trace["maxPopulationSE"],
              trace["normDrift"], trace["energyDriftEV"])
```

The input holds a fixed electronic cut and a finite harmonic bath. Both isotopes start from their own vibrational ground state. The drive is a vertical impulse. Transfer time is the first crossing of 1 − exp(−1) in acceptor population scaled relative to its initial value. An absent crossing is returned as `None`. Extend the observation window before comparing such cases. Finite-time transfer and weak emission do not give an absolute product yield.

## Execution and numerical controls

The extended kernel runs for 511, 1023 or 2047 points with 4–128 interpolation knots and at least four bath modes when the checked spline factorization succeeds. The maximum grid size remains 2047. A compatible library exports `aether_esipt_wide_v1`. On older builds and unsupported grids, or after a native failure, the SciPy calculation uses the requested physical inputs. Disable native execution with `AETHER_OBSERVATION_NATIVE=0` to check a result independently.

Each active large-grid worker owns 21(N+1) doubles of temporary storage, or 84, 168 and 336 KiB for the three sizes. This excludes the immutable tables, bath, output arrays, and fixed-size local variables. The scratch buffer is allocated on worker entry. Each level of the sine transform reuses its child workspace. The larger arrays do not depend on the native thread stack size.

Keep the temperature, random seed, initial ensemble, interval and output spacing fixed for a spatial comparison. Then refine the time step separately. Compare transfer times and population traces with the variability across independently seeded ensembles. A reproducible single seed does not establish sampling convergence.
