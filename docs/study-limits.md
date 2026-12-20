# Project deadlines and retained research results

Set `job.maxSeconds` to a positive integer in seconds when using `accuracy`, `theorySpectrum`, or `quantumStudy`. The project must have at least that much time left. Check `snapshot` and the operator budget before submitting. The default operator ceiling is 168 hours, adjustable with `AETHER_MAX_HOURS` up to one year. CPU and memory settings still apply. In nested studies, a smaller internal budget may stop the solver earlier. The local process watchdog adds six seconds for shutdown and output. The paired Node client allows 25 seconds for startup and transfer. Client-side timeouts outside Aether may still need configuration. After disconnecting, inspect the project's reports before retrying.

In a persistent project, `quantumReports`, `spectrumReports` and `accuracyReports` each retain all completed reports, oldest first. Request only the metadata to browse large runs.

```json
{"op":"quantumReports","offset":0,"limit":100,"summary":true}
```

Pass a row's zero-based `offset` and `limit:1` to load its input, result and digest. Without parameters these methods return every full record. Use paging to fit the paired client's 128 MiB transfer limit. `export` embeds complete results and can require substantial RAM.

`study.json` indexes files under `study-reports/` in the same project folder. Copy both when backing up. New results are written before the index is committed. A changed file triggers a checksum error on full retrieval or export. Checksums check integrity, not authorship. Older inline records remain readable. Results already discarded under the former 50-record retention policy cannot be recovered from that index. Temporary sessions keep their records only in memory.

`node --test tests/study-reports.test.cjs` uses a local fixture to check 56 entries after reopening, inline compatibility, paging, transfer into a project archive, corruption detection and long-delay scheduling.
