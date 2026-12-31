# Running independent Study points together

Run checkout commands from `source/` unless specified otherwise.

Use this scheduler when each point is a complete CPU calculation. By default, a fresh local process evaluates each point, one at a time. Threads only coordinate those processes.

## Short serial molecular studies

For a series of small PySCF jobs, set `reuse_worker=True` in `Study.resume` or `Study.sweep`. This shares the Python interpreter and imported numerical libraries during one call. Each point still builds a new molecule and solver in its own working directory. The ledger records a separate input, result, validation decision, checksum and elapsed time for each attempt. The first point pays the interpreter startup cost. Measure the whole call when comparing throughput.

```python
from aether_research import Study

s = Study("N2 serial", root="studies")
spec = dict(kind="pyscf", method="rhf", cores=1, memoryMB=512,
            atoms=[dict(el="N", x=0., y=0., z=z) for z in (0., 1.1)])
plan = s.sweep(spec, basis=["sto-3g", "3-21g", "6-31g"], plan_only=True)
rows = s.resume(plan.ids, max_new=3, reuse_worker=True).records
for row in rows:
    print(row["status"], row.get("workerPoint"), row["metrics"])
```

Use `"reuseWorker":true` on MCP `aether_sweep` and `aether_resume`. This option requires `workers=1`. Existing job-count, CPU, memory and timeout controls apply. A timeout ends the worker and fails that point. The next eligible point gets a new process. A point is never silently retried. The optional `workerPoint` field is the one-based request number in the current process. Completed jobs remain eligible for ordinary ledger reuse.

Eligible jobs use the local PySCF CPU driver with RHF, UHF, PBE, PBE0, B3LYP, MP2, CCSD or CCSD(T). A different core or memory reservation, an incompatible job, a solver error, or the end of the call closes the worker. It also retires at 32 points or when measured peak process memory exceeds 75% of the requested memory after a calculation. This is a recycling policy, not a hard memory limit. GPU runs, custom basis libraries, explicit ECP maps, other engines and external skills retain separate processes. Leave the option off for independent clean-process checks.

## Parallel CPU studies

```python
from runpy import run_path
Study = run_path("bridge/study_api.py")["Study"]
s = Study("N2 basis scan", root="studies")
spec = dict(kind="pyscf", method="rhf", cores=1, memoryMB=512,
            atoms=[dict(el="N", x=0, y=0, z=z) for z in (0., 1.10)])
budget = dict(workers=2, max_cores=2, max_memory_mb=1024)
runs = s.sweep(spec, basis=["sto-3g", "3-21g", "6-31g", "cc-pvdz"],
               max_new=2, **budget)
s.resume(runs.ids, **budget)
for job in runs.records:
    print(job["status"], job["metrics"], job["error"])
```

`workers` caps simultaneous calculations. Each point reserves its solver's `cores` and `memoryMB`. A smaller point can start while a larger one is waiting for capacity. Results stay in the original order. `max_new` counts new attempts, including failed attempts. It excludes cache hits and live claims. Use `max_new=0` to plan, or `plan_only=True` with `sweep`.

## MCP

Launch `python -I bridge/study_mcp.py --root studies --max-workers 2 --max-cores 2 --max-memory-mb 1024`. Inspect `aether_capabilities.localSchedule` for the local caps and supported CPU job kinds. Add `"workers":2, "maxCores":2, "maxMemoryMB":1024` to `aether_sweep` or `aether_resume`. Use `maxNew` for the count. `aether_monitor` shows each attempt's reservation and the `local_schedule` event. Worker timeout still applies separately to each process.

Constructor limits `max_workers`, `max_cores` and `max_memory_mb` mirror the CLI options. `AETHER_MAX_CONCURRENT`, `AETHER_MAX_CORES` and `AETHER_MAX_MEMORY_MB` can lower the operator limits. The host ceilings are its detected CPU allocation and 75% of physical memory, reduced by detected cgroup limits. A request exceeding the effective ceiling is rejected.

## What the budget covers

- Only CPU jobs with known resource defaults can enter the budgeted scheduler. These include molecular PySCF, selected CI, local and periodic NEO, bands and supported molecular spectroscopy methods. GPU, automatic device choice, nested schedulers and unmodelled jobs require the ordinary sequential route. Explicit CPU or RAM operator caps also require budgetable jobs in sequential mode.
- Every pending point selected for a budgeted resume is checked before any launches, even when `max_new` is smaller. An oversized request stays pending. The scheduler preserves the input and solver checks. An unsupported method or invalid scientific input can still fail within the worker.
- Each budgeted claim checks running jobs in the same SQLite study on this host under a write transaction. Live and foreign claims stay untouched. Dead local owners are recoverable. Points blocked by another caller can stay pending for a later `resume`. Failed or excluded attempts retain their evidence. Use `retry` to make a new attempt.
- Memory is the sum of declared solver budgets. Interpreter overhead, IO buffers and library thread pools can increase actual usage. Leave extra headroom. There is no global operating-system quota or coordination with other projects. This routine launches no remote or paid services.

## Validation

The scan above used four fresh ledgers and 16 distinct process launches in serial, parallel, parallel, serial order. Each point used one CPU core and 512 MB. Windows, Python 3.13.12, PySCF 2.15.1.

| Workers | End-to-end times including setup, processes and reading results | Maximum energy change vs first scan |
|---|---|---|
| 1 | 16.77 s, 16.98 s | 0 Ha |
| 2 | 8.77 s, 8.19 s | 0 Ha |

Aggregate elapsed-time ratio was 1.99×. An earlier check of the same workload before grouping jobs by reservation measured 1.39× with the same energies. This four-point batch did not stress the grouping logic. Timings on a shared machine vary. These tests measure throughput including startup. They cannot establish a speedup for a single SCF, accuracy against experiment or scaling on a cluster.
