"""Compare exact J-K/2 layouts across nonlinear field SCF updates.
This small probe uses real density matrices, not random coefficients.
"""
from pathlib import Path
import os
import sys
import time
import json
import statistics
import argparse
from unittest.mock import patch
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.sparse import csc_matrix,csr_matrix
from pyscf import scf, gto, lib
from pyscf.tdscf.rhf import get_ab
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'bridge'))
import desktop_native as native
import aether_scf as hf
import response


def trial(name,geom,counts,repeats):
    mol=gto.M(atom=geom,basis='cc-pvdz',verbose=0)
    mf=scf.RHF(mol)
    mf.chkfile=None
    mf.conv_tol=1e-12
    mf.conv_tol_grad=1e-8
    mf.kernel()
    assert mf.converged
    n=mol.nao
    no=mol.nelectron//2
    curvature=sum(get_ab(mf)).reshape([no*(n-no)]*2)
    position=mol.intor('int1e_r',comp=3)
    eri=mf._eri
    core=mf.get_hcore()
    assert native.half_exchange(eri,n) is not None
    def build(tag):
        if tag=='dense':
            return hf._pair_maps(eri,n,False)[0]
        half=native.half_exchange(eri,n)
        charge=lib.unpack_tril(np.subtract(eri,half,out=half))
        if tag=='rustCSC':
            return csc_matrix(charge)
        if tag=='rustCSR':
            return csr_matrix(charge)
        return charge
    base=build('dense')
    np.testing.assert_array_equal(base,build('rust'))
    path=root/'bridge'/'aether_scf.py'
    for scratch in (0,eri.nbytes):
        np.testing.assert_array_equal(base,response._response_charge(path,eri,n,scratch))
    data=[]
    for count in counts:
        delta=np.array([np.eye(3)[k%3]*(-1 if (k//3)%2 else 1)*(.0001+.00002*(k//6)) for k in range(count)])
        cores=core+np.einsum('mx,xij->mij',delta,position)
        tags=['dense','rust','rustCSC','rustCSR']
        times={key:[] for key in tags}
        deviations={}
        for j in range(-1,repeats):
            for tag in (tags if j%2 else tags[::-1]):
                with patch.object(response,'_response_charge',lambda *args: build(tag)):
                    start=time.perf_counter()
                    states=response._field_batch(mf,cores,curvature)
                    elapsed=(time.perf_counter()-start)*1000
                assert all(states)
                energies=[q.e_tot for q in states]
                cycles=[q.cycles for q in states]
                if tag=='dense' and j==-1:
                    check=np.asarray(energies)
                    iterations=cycles
                error=max(abs(check-energies))
                assert error < 2e-12 and iterations==cycles,(name,count,tag,error,cycles)
                deviations[tag]=float(error)
                if j>=0:
                    times[tag].append(round(elapsed,5))
        med={tag:statistics.median(v) for tag,v in times.items()}
        print(name,count,med,flush=True)
        data.append(dict(system=name,fields=count,fill=np.count_nonzero(base)/base.size,
                         cycles=cycles[0],timesMs=times,mediansMs=med,maxErrorHa=deviations))
    return data


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path)
    ap.add_argument('--repeats',type=int,default=5)
    args=ap.parse_args()
    records=[]
    for name,geom in [('N2','N 0 0 0;N 0 0 1.098'),('H2O','O 0 0 0;H 0 .756 .586;H 0 -.756 .586')]:
        records.extend(trial(name,geom,[1,6,19],args.repeats))
    if args.output:
        args.output.write_text(json.dumps(records,indent=2)+'\n')
