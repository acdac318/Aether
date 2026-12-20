"""One MPI process per independent SCF initialization strategy, with per-frame checks."""
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
import time

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["PYSCF_CONFIG_FILE"] = os.devnull


def fingerprint(rows):
    # The digest covers float values as returned, without tolerance or rounding.
    record = [{key:{k:v for k,v in run.items() if k not in ("seconds","guessSeconds")}
               for key,run in frame["runs"].items()} for frame in rows]
    return hashlib.sha256(json.dumps(record, sort_keys=True, allow_nan=False).encode()).hexdigest()


def main():
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    try:
        start = time.perf_counter()
        if len(sys.argv) != 2:
            raise ValueError("Supply one local JSON job path to the MPI launcher.")
        raw = None
        if comm.rank == 0:
            with Path(sys.argv[1]).open("rb") as stream:
                raw = stream.read(2**20+1)
            if len(raw)>2**20:
                raise ValueError("Input exceeds 1 MiB.")
        raw = comm.bcast(raw, root=0)
        code = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"predictive_scf.py"))
        code["lib"].num_threads(1)
        comm.Barrier()
        begin = time.perf_counter()
        result = code["calculate"](json.loads(raw.decode("utf-8-sig")),comm=comm)
        comm.Barrier()
        elapsed = time.perf_counter()-begin
        stamp = fingerprint(result["rows"])
        if len(set(comm.allgather(stamp)))!=1:
            raise RuntimeError("MPI rank audit records disagree.")
        if comm.rank==0:
            result["inputSHA256"] = hashlib.sha256(raw).hexdigest()
            result["mpi"] = dict(vendor=MPI.get_vendor(),ranks=comm.size,threadsPerRank=1,
                                 auditSHA256=stamp,scanSeconds=elapsed,
                                 withImportsSeconds=time.perf_counter()-start)
            print(json.dumps(result,allow_nan=False))
        return int(result["status"]!="verified")
    except Exception as exc:
        print(f"Rank {comm.rank}: {exc}",file=sys.stderr,flush=True)
        comm.Abort(2)


if __name__=="__main__":
    sys.exit(main())
