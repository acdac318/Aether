"""Recalculate the paper's LiH system with a radial or an angular nuclear basis.

Run on the unmodified study engine or point --engine at bridge/periodic_neo.py
in a compatible build. Writes only to a new directory outside the data folder.
"""
import argparse
import json
import os
from pathlib import Path
import runpy
import time

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engine',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--mesh',nargs='+',choices=(1,2,3,4),type=int,default=[2])
    args=parser.parse_args()
    args.out.mkdir(exist_ok=False,parents=True)
    for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS']:
        os.environ[var]='1'
    calculate=runpy.run_path(str(args.engine.resolve()))['calculate']
    data=Path(__file__).resolve().parent/'data'
    for mesh in args.mesh:
        for label,angular in [('s',None),('spdf',dict(p=[10],d=[15],f=[20]))]:
            job=json.loads((data/f'LiH{mesh}-in.json').read_bytes())
            # Use the same allocation in both paths. The 4^3 angular calculation
            # needs more room than the historical 1024 MiB radial input.
            if mesh==4:
                job['memoryMB']=2048
            if angular:
                job['angular']=angular
            start=time.perf_counter()
            result=calculate(job)
            if not result['converged']:
                raise RuntimeError(f'{mesh}: {label} failed convergence')
            (args.out/f'LiH{mesh}-{label}.json').write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf-8')
            print(mesh,label,round(time.perf_counter()-start,2),result['deltaGapMeV'],flush=True)
if __name__=='__main__':
    main()
