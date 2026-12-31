# ORCA study control on a Slurm submission host

Run checkout commands from `source/` unless specified otherwise.

This local prototype complements the [single-job Slurm terminal](slurm-run.md). It uses the Python standard library. No connection, allocation or installation of a site worker is implied. The tested transport is a simulator. Production deployment needs separate site approval, zero-cost accounting for the workers and reviewers, a tested gateway, verified staging and a live acceptance test.

## Inspect a plan offline

After creating a local ledger, run the following command for a read-only
terminal monitor. The JSON form includes event history. Neither command
advances a study or contacts the scheduler.

```sh
python -I -B bridge/orca_controller.py study.sqlite
python -I -B bridge/orca_controller.py study.sqlite --json
```

Pass the reviewed digest via `--plan-sha256` to detect a different plan.
Only open trusted site ledgers. Keep the ledger on a filesystem with working
SQLite locks and one controlling host.

Run this in a disposable directory with `bridge` on the Python import path. The artificial digest below is only for a dry run.

```python
import json
from orca_controller import Controller, input_key

limits = dict(jobs=2, cpus=32, perJobCpus=16, memoryMiB=16384,
              storageBytes=32*1024**3, generations={"pilot": 3})
def task(name, depends):
    return dict(id=name, generation="pilot", cpus=8, minutes=15, memoryMiB=4096,
                reserveBytes=1024**3, inputKey=input_key(name.encode(), "a"*64),
                requires=["stability","target","seed"], depends=depends)

plan = [task("first", {}), task("recheck", {"first": "verified"}),
        task("other-seed", {"first": "unstable"})]
study = Controller("study.sqlite", plan, limits)
print(json.dumps(study.monitor(), indent=2))
```

A task represents one exact reviewed deck. Use `input_key(deck_bytes, engine_sha256, companions)` with a dictionary of *all* companion names and SHA-256 digests including orbitals, Hessians, basis files and any environment manifest. Changing the deck, build or side files changes its identity. List parents first. Each parent must reach its specified outcome. Repeated input keys, unknown conditions, cyclic dependencies, invalid resource requests and plans exceeding the finite generation caps are rejected. Dependencies that cannot pass stay waiting with `waitingFor` in the monitor.

## Select CPU allocations from measured runs

Use `recommend(features, history, [4,8,16], limits, count=4, free_bytes=...)` for a transparent estimate. Each verified history row contains `features`, `outcome="verified"`, `cpus`, `wallSeconds`, `waitSeconds`, `cpuSeconds`, `peakMiB` and `storageBytes`. Record stage timings inside the result receipt's `metrics` when available. Leave unavailable timing fields absent. Never convert a missing duration into zero.

* Match site, task, method, basis, openShell, solvent, grid and seeded exactly.
* Rank similar cases by the sum of absolute log ratios for atoms, electrons, basisFunctions and recent scfIterations. The locality limits are a factor of 1.25 on each size and 2 on the iteration count.
* By default use the nearest seven successful examples per CPU width, requiring at least three. The median queue plus median execution time estimates single-job latency. Estimated wave latency uses the number of resource-limited waves, with CPU time as a tie breaker. RAM and storage use the largest nearby observation. These are planning heuristics. They cannot guarantee runtime or memory.
* `choose_variant(variants, features, history, limits, count=4, objective="wave")` selects among pre-reviewed CPU-specific variants with distinct input keys. Use `objective="individual"` for single-job latency. The planner excludes allocations without adequate evidence, memory, disk or time. A missing selection requires calibration or a budget review. No CPU-specific deck is generated or changed automatically.

In the synthetic test, 16 CPUs minimize single-job latency and 8 CPUs minimize four-job elapsed time under a 16-CPU pool. This is an allocation test, not a measurement of hardware performance.

## Site contract and recovery

Keep the database on the protected submission host, independent of client availability. Use a private directory on a filesystem supporting reliable SQLite write locks. Restrict write access to one trusted operator. Do not place the ledger on a desktop synchronization share. Use the same ledger on every resumption. Creating a new ledger creates a distinct project. The controller does not discover unrelated submissions or take over any preexisting projects.

The operator supplies `Slurm(site=..., command=..., staged=..., capacity=..., collect=...)`. These are trusted host-side callbacks outside the calculation JSON. There is no general script or subprocess interface exposed to the study.

* `command(argv)` handles only the supplied fixed Slurm command templates. The site gateway must pin the executable paths and working directory, secure SSH host verification and allocation, and return command output as text. An absent queue row returns empty text so accounting can be queried. Disconnects raise exceptions. The existing SSH command allowlist in `slurm.cjs` is unchanged.
* `staged(inputKey)` independently rehashes all artifacts and verifies input allowlists, ORCA resources, licensing and reviewed engine build. It returns the computed input key. The site-installed `aether-orca-worker.sh` receives an opaque token and digest. It must recheck these on the compute node, use an exclusive, fresh directory and publish immutable artifacts. The adapter does not send research files.
* `capacity()` returns integer `freeBytes`, `usedBytes` for this project, `freeCpus` and `freeMemoryMiB`. Reservations include running, pending and uncertain jobs. The preflight conservatively counts these against available space. The science limits apply to calculation jobs. Each afterany reviewer additionally requests one task, 256 MiB and two minutes. The site must reserve and enforce reviewer capacity and zero cost separately. If the site's total quota includes reviewers, subtract their allocation from the calculation envelope before approval.
* `collect(token, job_id)` returns a verified receipt and raw output bytes. Require authenticated local provenance. The receipt includes `jobId`, `inputKey`, `sha256`, `result` and optional `metrics`. Build `result` from `from_review(review, seed_digest_matches=..., state_matches=...)` with the output of `bridge/orca-results.cjs` and independent seed and electronic-state checks. Select every relevant gate in `requires`. ORCA termination, SCF, parser verification and each requested gate must pass. Unknown evidence goes to review. Stable means only in the tested subspace. An IRC endpoint still needs independent validation.
* The protected operator supplies the exact `project`, `planSHA256`, `site`, `noAdditionalCost=True`, `maxCost=0` and `afterany=True` permit separately from the input. A permit is an explicit integration contract for a trusted caller. It is not a signature or a billing API. The gateway must independently enforce authorization.
* Call `study.advance(backend, permit, owner_wait=30)` on the site. The site-installed `aether-orca-review.sh` receives a token and calculation ID via `afterany`. Its job is to call the same controller on the original plan. Operator supervision is required for ambiguous accounting, a missing review receipt, or a review blocked longer than the lock wait. Monitoring is available in `study.monitor()` as a JSON-ready job map, reservation totals and event history.

The controller commits `SUBMIT_UNKNOWN` before submitting. On response loss it looks up the exact token through squeue and sacct. No match leaves the allocation reserved. Ambiguous records and changed checksums stop progression. A lost review acknowledgment does not trigger another review submission. A host operator can invoke the same review tick to reconcile. The separate SQLite ownership lock is released on process exit. The event log remains append-only.

## Local acceptance tests

Run `python -B tests/orca_controller_test.py -v` from the source directory. Eleven tests passed on the development host with synthetic inputs only. The simulations cover client shutdown, restart with live jobs, two simultaneous completions, controller ownership, SSH disconnect, lost submission response, accounting lag, CPU, RAM and storage rejection, scheduler OOM and timeout, engine error, SCF failure, instability, target mismatch, geometry iteration limit 36, artifact changes, generation caps, permits and allocation choice. There was no production interruption or actual Slurm submission. No cluster throughput or migration result follows from these tests.
