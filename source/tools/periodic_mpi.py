"""One periodic NEO calculation, or an ordered JSONL batch in one MPI group."""
from contextlib import redirect_stdout
import gc
import json
import os
import runpy
import sys
import time
from pathlib import Path

for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'

def timing_key(job):
    """Match exact CPU jobs within an operator-supplied local timing history."""
    import hashlib
    import platform
    root=Path(__file__).resolve().parents[1]
    h=hashlib.sha256(json.dumps(job,sort_keys=True,allow_nan=False).encode())
    for name in ('periodic_neo.py','bands.py','bloch_grid.py','separable_ao.py',
                 'gamma_fields.py','ice_nonlocal.py','fragment_solver.py','periodic_epc.py',
                 'periodic_gradient.py','angular_nuclei.py','spectral.py','cubic_grid.py'):
        path=root/'bridge'/name
        if path.is_file():
            h.update(hashlib.sha256(path.read_bytes()).digest())
    native=os.environ.get('AETHER_RADIAL_LIBRARY')
    if native and Path(native).is_absolute() and Path(native).is_file():
        with Path(native).open('rb') as binary:
            digest=hashlib.sha256()
            for chunk in iter(lambda:binary.read(65536),b''):
                digest.update(chunk)
        h.update(digest.digest())
    h.update(Path(__file__).read_bytes())
    h.update(str((sys.version_info[:3],platform.system(),platform.machine(),os.cpu_count(),
                  os.environ.get('OPENBLAS_CORETYPE'),os.environ.get('NPY_DISABLE_CPU_FEATURES'))).encode())
    return h.hexdigest()


def run_jobs(comm,args):
    batch=args[:1]==['--batch']
    inputs=args[1:] if batch else args
    index=0
    try:
        group_start=time.perf_counter()
        if not inputs or (not batch and len(inputs)!=1):
            raise ValueError('Usage: mpiexec -n 2 python tools/periodic_mpi.py INPUT.json | --batch INPUT.json [...]')
        for index,path in enumerate(inputs,1):
            if index==1:
                start=group_start
            else:
                start=time.perf_counter()
                # Solver closures can retain large arrays via cycles.
                gc.collect()
            job=None
            if comm.rank==0:
                with Path(path).open(encoding='utf-8-sig') as file:
                    job=json.loads(file.read(131073))
                    if batch and file.read(1):
                        raise ValueError('Batch input exceeds the single-job reader size')
            job=comm.bcast(job,root=0)
            key=(timing_key(job) if comm.rank==0 and not batch and isinstance(job,dict)
                 and job.get('kind')=='periodicNEO' else None)
            with redirect_stdout(sys.stderr):
                if index==1:
                    run=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/periodic_neo.py'))['calculate']
                result=run(job,comm=comm)
            comm.Barrier()
            if comm.rank==0:
                end=time.perf_counter()
                result['acceleration']['wallSeconds']=end-start
                if key:
                    result['acceleration']['timingKey']=key
                if batch:
                    result['acceleration'].update(batchIndex=index,batchSize=len(inputs),
                                                  groupWallSeconds=end-group_start)
                print(json.dumps(result,allow_nan=False),flush=True)
            del result,job
    except (Exception,KeyboardInterrupt,SystemExit) as exc:
        where=f', job {index}/{len(inputs)}' if batch and index else ''
        print(f'Rank {comm.rank}{where}: {exc}',file=sys.stderr,flush=True)
        # Another rank may already be inside bcast, Barrier or the solver.
        # A second collective here would deadlock when just one rank fails.
        comm.Abort(1)
        raise


def main():
    from mpi4py import MPI
    run_jobs(MPI.COMM_WORLD,sys.argv[1:])

if __name__=='__main__':main()

