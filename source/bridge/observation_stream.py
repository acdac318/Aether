"""Run trusted local open-system or ESIPT inputs without restarting Python.

One UTF-8 quantumObservation job per line, one JSON result envelope per line.
No network listener, remote execution, persistent session data or result reuse.
The calling process must enforce its own time and memory budget.
"""
import argparse
import contextlib
import json
from pathlib import Path
import runpy
import sys


def serve(source, sink, *, cores=1, cap=8 << 20):
    if type(cores)!=int or not 1<=cores<=64 or type(cap)!=int or cap<1:
        raise ValueError('Invalid observation stream budget')
    calculate = runpy.run_path(str(Path(__file__).with_name('quantum_observation.py')))['calculate']
    index=0
    while True:
        raw = source.readline(cap+1)
        if not raw:
            break
        index+=1
        try:
            if len(raw)>cap:
                while raw and not raw.endswith(b'\n'):
                    raw=source.readline(cap+1)
                raise ValueError('Record exceeds input limit')
            job=json.loads(raw.decode('utf-8'))
            if not isinstance(job,dict) or job.get('kind')!='quantumObservation' or job.get('engine') not in ('open','esipt'):
                raise ValueError('Expected a local open or esipt observation job')
            if type(job.setdefault('cores',cores))!=int or not 1<=job['cores']<=cores:
                raise ValueError('Request exceeds the stream CPU budget')
            with contextlib.redirect_stdout(sys.stderr):
                result=calculate(job)
            output=json.dumps(dict(index=index,ok=True,result=result),separators=(',',':'),allow_nan=False)
            del result
        except (ValueError,TypeError,KeyError,RuntimeError,OverflowError,IndexError,ArithmeticError) as exc:
            output=json.dumps(dict(index=index,ok=False,error=type(exc).__name__,message=str(exc)[:240]))
        sink.write(output.encode('utf-8')+b'\n')
        sink.flush()
        del output


if __name__=='__main__':
    import os
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cores',type=int,default=1,choices=range(1,65),metavar='1..64')
    opt=p.parse_args()
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[key]='1'
    serve(sys.stdin.buffer,sys.stdout.buffer,cores=opt.cores)
