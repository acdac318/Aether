"""Optional full-precision propagators. Only local builds or an explicit host path."""
import ctypes
import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path
import sysconfig


ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "_observation_native" / sysconfig.get_platform()
SOURCES = ("esipt_steps.c", "open_steps.c")
BINARY = "kernels.dll" if os.name == "nt" else "kernels.so"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=4)
def _load(override):
    try:
        if override:
            path = Path(override)
            if not path.is_absolute():
                return None
        else:
            path = BUILD / BINARY
            record = json.loads((BUILD / "build.json").read_text("utf-8"))
            if any(record[name] != digest(ROOT / name) for name in SOURCES):
                return None
            if record[BINARY] != digest(path):
                return None
        return ctypes.CDLL(str(path))
    except (OSError, ValueError, TypeError, KeyError):
        return None


def library():
    if os.environ.get("AETHER_OBSERVATION_NATIVE", "1") == "0":
        return None
    return _load(os.environ.get("AETHER_OBSERVATION_LIBRARY"))


@lru_cache(maxsize=1)
def _workers(pid, count):
    # Do not reuse the parent's pool after fork. Idle threads do no numerical work.
    from concurrent.futures import ThreadPoolExecutor
    return ThreadPoolExecutor(count, thread_name_prefix="aether-trajectory")


def pool(count, cores=None):
    try:
        budget = int(os.getenv("AETHER_OBSERVATION_THREADS",
                               str(cores) if cores else os.getenv("OMP_NUM_THREADS", "16")))
    except ValueError:
        budget = 1
    cpu = getattr(os, "process_cpu_count", os.cpu_count)() or 1
    workers = min(budget, cpu, 32, count, cores or 32)
    return _workers(os.getpid(), workers) if workers > 1 else None
