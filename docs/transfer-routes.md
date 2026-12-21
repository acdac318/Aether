# Compare simultaneous and ordered transfer paths

[Example job](../source/examples/transfer-routes.json) · [Fixed-endpoint model](instanton.md) · [Tests](../source/tests/transfer_routes_test.py)

`transferRoutes` explores whether different guesses for a sequence of transfers converge to the same or distinct local minima of the Euclidean action. Each start is optimized independently, including its own bead refinement. The final crossing order is free to change. Use these results to select model paths for closer study.

Run from the Aether directory with Python, NumPy and SciPy.

```python
import json, runpy
from pathlib import Path

calculate = runpy.run_path("bridge/transfer_routes.py")["calculate"]
job = json.loads(Path("examples/transfer-routes.json").read_text(encoding="utf8"))
result = calculate(job)
print(result["converged"], result["comparison"])
for isotope in ("H", "D"):
    for route in result[isotope]["routes"]:
        print(isotope, route["starts"], route["actionOverHbar"], route["crossingGroups"])
```

## Configure the search

Supply `kind: "transferRoutes"` and a nested `surface` object with `kind: "instanton"`, at least two transfer coordinates and any coupled harmonic coordinates. The [instanton settings](instanton.md) specify the masses, potential, imaginary time, grids and tolerances. Omit `initialPathA` and `seedOffsetsFs` because the search generates its own starts. Mark individual H coordinates with `deuterate: true` to repeat the entire search with those masses changed. Without marked coordinates, only the reference search runs.

| Field | Default | Effect |
| --- | --- | --- |
| `maxOrders` | 12 | Maximum number of ordered initial paths, in addition to the simultaneous start |
| `orders` | automatic | Explicit list of unique permutations of all transfer labels. Omit `maxOrders` when using this option |
| `offsetSpanFs` | 30% of duration | Separation in imaginary time from the first to the last initial center. Interior centers are evenly spaced |
| `pathToleranceA` | 0.005 Å | Maximum absolute displacement for merging aligned paths |
| `synchronousWindowFs` | 1 fs | Largest separation between first and last midpoint crossings within one group |

For example, `"orders": [["H2","H1"]]` runs the simultaneous guess and one guess with H2 leading H1. Automatic enumeration first uses rotations of the supplied transfer order and their reversals, then fills the remaining budget in permutation order without duplicates. The `starts` array records the exact offsets relative to half the duration. `allOrdersSeeded` refers to permutations at that one spacing. Other spacings and partially simultaneous starts can lead to additional solutions.

Top-level `cores`, `memoryMB` and `maxSeconds` take precedence over their counterparts in `surface`. A single deadline covers all starts and isotopes, including path comparisons. The solver estimates memory before constructing permutations and stores full trajectories once per distinct converged route. Native optimizer calls can overrun the deadline. Reduce the number of starts, grid size or coordinate count if necessary.

## Read the results

1. Review `H.attempts` and, when applicable, `D.attempts`. Start 0 is the simultaneous guess. Each row contains its optimized action, midpoint diagnostics and grid refinements. Failed starts have a null route and remain visible in the chart. The overall numerical flag requires every attempted start to converge.
2. Inspect `routes`, ranked within each isotope by S/ħ. Each route includes the finest path, potential, kinetic fractions, `representative` start and all matching `starts`. IDs begin at 1. `bestRoute` is null if no start converged. `collapsedStarts` counts the additional starts that reached an existing solution. IDs are local ranks and can denote different paths in H and D.
3. Compare `crossingGroups`. Each group starts with the earliest remaining first midpoint crossing and includes transfers within the chosen window of that crossing. Label order within a group is alphabetical. Vary the window before interpreting a change. Imaginary-time groupings cannot establish real-time delays or chemical intermediates.
4. Check `comparison.status`. `possibleOrderChange` is true only if the numerically resolved, lowest-action groups differ. It is null for an incomplete calculation, a missing isotope, ambiguous recrossings, conflicting group assignments within a merged route, or multiple competitive routes within `surface.actionTolerance` of the best action. A materially lower best action after increasing masses flags a search problem. `deltaActionDMinusH` is dimensionless.

**Coalescence criterion.** Paths are compared in order of increasing action, always against the minimum-action representative of a cluster. Each path is translated so the mean of its first midpoint crossings is at time zero. The comparison linearly interpolates both paths on their combined knot times and holds endpoints constant outside their windows. Merging requires the largest coordinate difference to be within `pathToleranceA` and the absolute action difference to be within `surface.actionTolerance`. Transfer labels are preserved. No reflection, atom permutation, time reversal or nonlinear change of time is applied. Inspect the original unshifted paths for finite-window effects.

## Example interpretation

The supplied synthetic surface gives two distinct converged paths from three starts for each isotope. In both searches the lower-action path crosses H2 first. To test selective substitution, set `job["surface"]["coordinates"][1]["deuterate"] = False` and rerun. Increasing the mass at H1 alone favors the opposite order in this example. Labels identify the same coordinates after substitution.

This is a local search on an assumed potential at a fixed imaginary duration. It does not determine the global action minimum, tunnelling splitting, thermal rate, kinetic isotope effect or experimental mechanism. Repeat for other durations and seed spacings, check discretization and review the model against independent data. Run `python tests/transfer_routes_test.py` for the synthetic checks.
