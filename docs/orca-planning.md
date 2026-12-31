# Choosing ORCA allocations for a mixed Slurm study

Run checkout commands from `source/` unless specified otherwise.

`bridge/orca_planning.py` makes an offline proposal for the [site controller](orca-controller.md). It needs reviewed input variants and timing evidence. It cannot connect, stage files, submit work, grant a permit or determine whether an allocation costs money.

## Run a local example

From the source directory, inspect the synthetic fixture in `tests/orca_planning_test.py`. The following command runs the planner with that fixture.

```sh
python -B -c "import json,sys;sys.path.insert(0,'tests');from orca_planning_test import request;print(json.dumps(request()))" | python -I -B bridge/orca_planning.py
```

The fixture has two independent calculations and a third requiring both to be verified. A single calculation takes 35 simulated seconds with 8 CPUs or 50 seconds with 4 CPUs, including queue time. The projected schedule uses 4 CPUs twice concurrently, then 8 for the final task. All three take 85 simulated seconds. Three 8-CPU jobs take 105 simulated seconds under the same 8-CPU pool. Neither timing is a cluster measurement.

## Inputs and interpretation

The command accepts one JSON object on standard input. In Python with `bridge` on the import path, call `proposal = orca_planning.plan_study(**request)` with the same dictionary.

* `limits` uses the controller schema. Subtract the separate pool for site reviewers before setting calculation CPU, memory and active job limits. The controller checks live capacity again.
* `groups` lists tasks in topological order. Each supplies `features`, `modelSHA256` and a list of `variants`. Each variant wraps one full controller job as `task` and repeats the reviewed `modelSHA256`. Use one variant per CPU width. Every variant must have a unique `inputKey` computed from its exact deck, executable identity and companions. The planner never edits input files.
* An independent reviewer must generate the model digest from canonical scientific settings including geometry, ordering, engine, basis, charge, spin, seed, constraints, grids and convergence thresholds, excluding only allocation settings. The utility checks equality of these assertions and of dependency and science gates. It cannot establish that a supplied digest reflects a private deck.
* `history` adds unique `sampleId` and matching `modelSHA256` to the [controller timing records](orca-controller.md). Use immutable measurement IDs and all comparable repeats. Only verified outcomes contribute to predictions. A scheduler `TIMEOUT` or `OUT_OF_MEMORY` with the same `inputKey` excludes that deck from automatic selection pending review. The planner never fabricates missing observations.
* `max_core_minutes` caps the sum of requested CPU widths times wall limits for every task plus two core-minutes per afterany reviewer. `free_bytes` and the storage quota must cover all retained reservations. Both totals conservatively include conditional branches even when mutually exclusive. `max_queue_seconds` limits the median observed wait per calculation. Actual waits and actual memory peaks can exceed estimates.
* `samples` defaults to 3 comparable measurements per width. `search_limit` defaults to 4096 combinations. For a larger study use reviewed batches and carry forward remaining budgets and dependencies. Do not discard scientific gates to partition a study.

The search minimizes simulated elapsed time for the controller's list order, breaking ties by predicted CPU seconds then requested core-minutes. Pending jobs consume slots, CPUs and memory. Predictions cover calculation queue and execution times. They omit review latency, staging, changes in load and allocation failures. Every conditional branch is simulated as reachable. Only the controller can advance a real branch after verifying its parent outcomes.

Inspect `state`, `excluded`, `calibration` and `blocked`. The states `calibration`, `blocked`, `budget` and `search-limit` return no plan. Invalid CLI input exits with code 2. For a `review` proposal, inspect the schedule, limits, site, reviewed manifests and worst-case reservations. `Controller.from_prediction(path, proposal)` verifies the plan and limits against `planSHA256` before opening an offline ledger. A checksum detects accidental changes. It does not authorize work. The site operator must independently approve the site, immutable inputs, resources, charges and the separate controller permit.

Run `python -B tests/orca_planning_test.py -v` and `python -B tests/orca_controller_test.py -v`. These tests use synthetic data only. Production staging, live accounting, cost policy, measured forecast accuracy and failure recovery on an actual Slurm host remain unverified.
