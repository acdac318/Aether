"""Bitwise and same-host timing checks for periodic density, fields and LDA."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import statistics
import time

for variable in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[variable]='1'

import numpy as np
from pyscf.dft import libxc
from pyscf.pbc import gto

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge'/'periodic_neo.py'))
gf=runpy.run_path(str(root/'bridge'/'gamma_fields.py'))


def exact(a,b):
    assert a.dtype==b.dtype and a.shape==b.shape
    assert a.tobytes()==b.tobytes()


def radial():
    # Deliberately unsymmetric coordinates and an odd final tile.
    cell=gto.Cell(atom="H 0.1 0.2 0.3; H 0.65 0.1 0.2",
                  a=np.diag([3.,3.1,3.2]),basis='gth-szv',pseudo='gth-pade',verbose=0)
    cell.build()
    grid=(41,39,65)
    rho=np.random.default_rng(411).random(grid)
    fg=np.ascontiguousarray(np.fft.rfftn(rho))
    for kernel in [None,gf['kernel']()] if os.environ.get('AETHER_RADIAL_LIBRARY') else [None]:
        field,coul,_=gf['fields'](cell,grid,[0,1],[.2,.3,.4],False,lambda:None,None,kernel,1)
        ref=field.project(rho,fg.copy(),consume=True)
        original=fg.copy()
        actual=field.project(rho,fg,preserve=True)
        exact(original,fg)
        exact(actual,ref)
        exact(fg*coul,original*coul)


def density():
    rng=np.random.default_rng(912)
    for m in (1,7,23):
        a,b=rng.normal(size=(130,29)),rng.normal(size=(29,m))
        y=a@b
        exact(2*np.einsum('ij,ij->i',y,y),neo['_gamma_density'](a,b))


def paired(label,call,repeats):
    baseline=call(0)
    assert baseline==call(1)
    elapsed=[[],[]]
    cpu=[[],[]]
    for trial in range(repeats):
        for side in [trial&1,1-(trial&1)]:
            now=time.perf_counter()
            c=time.process_time()
            result=call(side)
            cpu[side].append(time.process_time()-c)
            elapsed[side].append(time.perf_counter()-now)
            assert result==baseline
    print(json.dumps(dict(test=label,wallSeconds=elapsed,cpuSeconds=cpu,
          medianWallSeconds=list(map(statistics.median,elapsed)),
          medianCpuSeconds=list(map(statistics.median,cpu)),result=baseline)),flush=True)


def xc(repeats,workers):
    rng=np.random.default_rng(423)
    rho=rng.random(7*131072+13)**8
    rho[:3]=[0.,1e-17,1e-6]
    field=rng.normal(size=rho.shape)
    def run(side):
        val,e=neo['_gamma_xc'](rho,field.copy(),libxc.eval_xc,lanes=workers if side else 1)
        return hashlib.sha256(val).hexdigest(),float(e).hex()
    paired('LDA/VWN serial and '+str(workers)+' workers',run,repeats)


def periodic(previous,repeats,workers=1):
    old=runpy.run_path(str(previous/'periodic_neo.py'))
    hydrogen=runpy.run_path(str(root/'tests'/'periodic_dc_test.py'))['hydrogen']
    job=dict(hydrogen([1,2,1],True),gammaKernel='stream',radialMode='stream',electronicSolver='full')
    if workers>1:
        if not (os.environ.get('AETHER_RUST_LIBRARY') and os.environ.get('AETHER_RADIAL_LIBRARY')):
            raise RuntimeError('For the parallel cell, configure both native libraries.')
        job.update(cores=workers,fftMesh=[81]*3)
    os.environ['AETHER_RUST_THREADS']=str(workers)
    def run(side):
        r=(old,neo)[side]['calculate'](job)
        assert r['converged']
        if side:
            assert r['acceleration']['streamedIsotopeFFT']
            assert r['acceleration']['xcWorkers']==min(workers,4)
        states=[r[k] for k in ('clamped','H','D')]
        digest=hashlib.sha256(json.dumps(states,sort_keys=True,allow_nan=False).encode()).hexdigest()
        return dict(stateSHA256=digest,deltaGapMeV=r['deltaGapMeV'],fftMesh=r['fftMesh'])
    paired('H4, GTH-SZV, Gamma, clamped and H/D, '+str(workers)+' cores',run,repeats)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--previous',type=Path,help='Trusted previous bridge directory')
    parser.add_argument('--repeats',type=int,default=5)
    parser.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    parser.add_argument('--parallel-cell',action='store_true',help='Use 81 cubed, native kernels and the requested core count')
    args=parser.parse_args()
    if args.repeats<1 or args.workers<1:
        parser.error('Request positive repeats and workers')
    density()
    radial()
    xc(args.repeats,args.workers)
    if args.previous:
        periodic(args.previous,args.repeats,args.workers if args.parallel_cell else 1)
