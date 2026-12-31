"""Run every pytest module exactly once, resetting solver memory between batches.

PySCF subtracts process RSS from the job's memory budget. A previous solver's
allocator or grid cache can otherwise change which integral path a test uses.
Keep the requested per-job limits and all numerical tests unchanged.
"""
from collections import defaultdict
from pathlib import Path
import subprocess
import sys


def groups(tests, limit=12):
    files = sorted(path for path in tests.rglob("*.py")
                   if path.name.startswith("test") or path.name.endswith("_test.py"))
    if not files:
        raise RuntimeError("No Python tests found")
    buckets = defaultdict(list)
    for path in files:
        family = next((prefix for prefix in ("fitted_", "neo", "optimization_", "periodic_", "observation_")
                       if path.name.startswith(prefix)), "general")
        buckets[family].append(path)
    batches = [batch[i:i + limit] for batch in buckets.values()
               for i in range(0, len(batch), limit)]
    if sorted(item for batch in batches for item in batch) != files:
        raise RuntimeError("Incomplete or duplicate Python test coverage")
    return batches


def main():
    root = Path(__file__).resolve().parents[2]
    batches = groups(root / "source/tests")
    print(f"{sum(map(len, batches))} test files across {len(batches)} processes", flush=True)
    failed = []
    for number, batch in enumerate(batches, 1):
        paths = [str(path.relative_to(root)) for path in batch]
        print(f"[{number}/{len(batches)}] {' '.join(paths)}", flush=True)
        result = subprocess.run([sys.executable, "-m", "pytest", "-ra", *paths], cwd=root)
        if result.returncode:
            failed.append(number)
    if failed:
        raise SystemExit(f"Failed test groups: {failed}")


if __name__ == "__main__":
    main()
