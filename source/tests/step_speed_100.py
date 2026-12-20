"""Alternating short, accuracy-gated ablations. Times include the operation under test.
Immutable operands (including a fixed matrix format) are prepared outside the timer.
No previous results are cached. Run from an offline environment with PySCF and SciPy.
"""
from pathlib import Path
import argparse
import json
import os
import platform
import statistics
import sys
import time
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import scipy
from scipy import fft, sparse, linalg
import pyscf
from pyscf import gto, scf, lib
from pyscf.dft import libxc
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'bridge'))
import desktop_native as native


def compare(label, stage, functions, results, repeats, tol=1e-11):
    """Rotate method order and reverse on alternate sweeps. Record every median."""
    names=list(functions)
    expected=np.asarray(functions[names[0]]())
    assert np.isfinite(expected).all()
    scale=max(1.,float(np.max(np.abs(expected))))
    groups={}
    for name, fn in functions.items():
        start=time.perf_counter_ns()
        value=np.asarray(fn())
        ns=time.perf_counter_ns()-start
        assert value.shape==expected.shape and np.isfinite(value).all()
        delta=float(np.max(np.abs(value.astype(float)-expected.astype(float))))
        groups[name]=dict(loops=int(max(1,min(200,round(250000/max(ns,1))))),
                          error=delta,ok=delta<=tol*scale,times=[])
    for rep in range(repeats):
        turn=rep%len(names)
        order=names[turn:]+names[:turn]
        for name in (order[::-1] if rep%2 else order):
            fn=functions[name]
            count=groups[name]['loops']
            t=time.perf_counter_ns()
            for _ in range(count):
                fn()
            groups[name]['times'].append(round((time.perf_counter_ns()-t)*.001/count,4))
    ref=statistics.median(groups[names[0]]['times'])
    for name, g in groups.items():
        g['medianUs']=statistics.median(g['times'])
        g['speedup']=round(ref/g['medianUs'],4)
    winner=min((k for k,g in groups.items() if g['ok']),key=lambda k:groups[k]['medianUs'])
    results.append(dict(system=label,stage=stage,baseline=names[0],methods=groups,
                        scale=scale,relativeLimit=tol,fastest=winner))
    print(label,stage,winner,groups[winner]['speedup'],flush=True)


def matrix_trials(label,stage,a,b,results,repeats):
    # A fixed operator, with one or several changing inputs. Format conversions
    # are deliberately excluded and must be amortized separately.
    assert np.array_equal(a,a.T)
    n=len(a)
    i,j=np.tril_indices(n)
    half=a[i,j]
    csr=sparse.csr_matrix(a)
    csc=csr.tocsc()
    nonzero=np.nonzero(np.any(a!=0,axis=0))[0]
    def reduced():
        return a[:,nonzero]@b[nonzero]
    def packed():
        return np.column_stack([linalg.blas.dspmv(n,1.,half,y) for y in b.T])
    def blocked():
        return np.vstack([a[k:k+32]@b for k in range(0,n,32)])
    def elementwise():
        return np.einsum('ij,jk->ik',a,b,optimize=False)
    def iterate():
        return np.column_stack([a@v for v in b.T])
    compare(label,stage,dict(dense=lambda:a@b, packed=packed, csr=lambda:csr@b,
            csc=lambda:csc@b, blocks=blocked, lazyColumns=reduced, einsum=elementwise,
            perColumn=iterate),results,repeats)


def molecule(label, atoms, basis, spin, results, repeats):
    mol=gto.M(atom=atoms,basis=basis,spin=spin,verbose=0)
    mf=scf.UHF(mol) if spin else scf.RHF(mol)
    history=[]
    def keep(env):
        d=env['dm']
        f=env['fock']
        s=env['s1e']
        t=f@d@s
        history.append((t-t.swapaxes(-1,-2)).reshape(-1).copy())
    mf.callback=keep
    mf.conv_tol=1.e-11
    mf.kernel()
    assert mf.converged
    dm=mf.make_rdm1()
    if spin:
        dm=dm.sum(axis=0)
    n=mol.nao
    i,j=np.tril_indices(n)
    p=len(i)
    eri=mol.intor('int2e',aosym='s8')
    raw=lib.unpack_tril(eri)
    # Comparisons for an SCF iteration and a batch of 6 response vectors.
    d=(dm[i,j]*np.where(i==j,1,2))[:,None]
    trials=np.column_stack([np.roll(d,k) for k in range(6)])
    matrix_trials(label,'J.single',raw,d,results,repeats)
    matrix_trials(label,'J.six',raw,trials,results,repeats)
    err=np.stack(history[-6:])
    gram=err@err.T
    b=np.ones((len(err),1))
    matrix_trials(label,'DIIS.gramProduct',gram,b,results,repeats)
    compare(label,'DIIS.history',dict(full=lambda:err@err.T,
            einsum=lambda:np.einsum('ik,jk->ij',err,err),
            incremental=lambda:append(gram[:-1,:-1],err)),results,repeats)
    indices=np.maximum.outer(np.arange(n),np.arange(n))
    lookup=indices*(indices+1)//2+np.minimum.outer(np.arange(n),np.arange(n))
    def dense_k():
        tensor=raw[lookup[:,:,None,None],lookup[None,None,:,:]]
        t=tensor.transpose(0,2,1,3)[i,j]
        return lib.pack_tril(.25*(t[:,i,j]+t[:,j,i]))
    def panel_k():
        dest=np.empty_like(eri)
        offset=0
        for a in range(n):
            m=a*(a+1)//2
            for ab in range(m,m+a+1):
                u,v=i[:ab+1],j[:ab+1]
                dest[offset:offset+ab+1]=.25*(raw[m+u,lookup[ab-m,v]]+raw[m+v,lookup[ab-m,u]])
                offset+=ab+1
        return dest
    modes=dict(expand=dense_k,rowStreaming=panel_k)
    if native.half_exchange(eri,n) is not None:
        modes['rustPacked']=lambda:native.half_exchange(eri,n)
    compare(label,'K.build',modes,results,repeats,0)
    # AO density on a real regularly sampled plane from the converged molecule.
    x=np.linspace(-5,5,65)
    pts=np.array(np.meshgrid(x,[0.],x)).reshape(3,-1).T
    ao=mol.eval_gto('GTOval_sph',pts)
    if spin:
        co=np.column_stack([c[:,occ>0] for c,occ in zip(mf.mo_coeff,mf.mo_occ)])
    else:
        co=mf.mo_coeff[:,mf.mo_occ>0]*np.sqrt(2.)
    def occ():
        wave=ao@co
        return np.einsum('ij,ij->i',wave,wave)
    def tiles():
        return np.concatenate([np.einsum('ij,ij->i',u@dm,u) for u in np.array_split(ao,8)])
    compare(label,'density',dict(dense=lambda:np.sum((ao@dm)*ao,axis=1),
            occupied=occ, blocked=tiles, einsum=lambda:np.einsum('ij,ij->i',ao@dm,ao),
            fused=lambda:np.einsum('ij,jk,ik->i',ao,dm,ao)),results,repeats)
    rho=occ()
    def direct():
        return ao.T@(rho[:,None]*ao)
    compare(label,'potential',dict(dense=direct,
            einsum=lambda:np.einsum('ki,k,kj->ij',ao,rho,ao),
            weighted=lambda:weighted(ao,rho),
            blocked=lambda:sum(ao[s].T@(rho[s,None]*ao[s]) for s in (slice(0,2048),slice(2048,None)))),
            results,repeats)
    def packed_mask():
        return np.unpackbits(np.packbits(rho>0),count=len(rho))
    compare(label,'density.support',dict(direct=lambda:rho>0,packed=packed_mask,
            index=lambda:np.isin(np.arange(len(rho)),np.flatnonzero(rho>0))),
            results,repeats,0)
    return rho


def append(prev,err):
    col=err@err[-1]
    out=np.empty((len(col),len(col)))
    out[:-1,:-1]=prev
    out[-1]=out[:,-1]=col
    return out


def weighted(a,r):
    z=a*np.sqrt(r[:,None])
    return z.T@z


def xc_trials(label,rho,results,repeats):
    def reference(r=rho):
        e,v=libxc.eval_xc('lda,vwn',r,spin=0,deriv=1)[:2]
        return e,v[0]
    def unique():
        distinct,inv=np.unique(rho,return_inverse=True)
        return np.asarray(reference(distinct))[:,inv]
    def skip():
        nz=rho>0
        out=np.zeros((2,len(rho)))
        out[:,nz]=np.array(reference(rho[nz]))
        return out
    rust=native.vwn_functions(libxc.eval_xc,None)
    modes=dict(libxc=reference, unique=unique, nonzero=skip,
               blocks=lambda:np.hstack([reference(r) for r in np.array_split(rho,4)]))
    if rust is not None:
        modes['rust']=lambda:rust(rho)
    compare(label,'XC',modes,results,repeats,1e-14)


def periodic(n,results,repeats):
    # Compact test field, with exact octant repetition on an odd grid.
    x=np.arange(n)-n//2
    u=x*x
    r2=u[:,None,None]+u[None,:,None]+u
    rho=np.exp(-.03*r2)
    label='radial'+str(n)
    xc_trials(label,rho.ravel(),results,repeats)
    rng=np.random.default_rng(271)
    xc_trials('irregular'+str(n),rng.random(n**3)**4,results,repeats)
    w=1./(1+r2[:,:,:n//2+1])
    def real():
        return fft.irfftn(fft.rfftn(rho)*w,s=rho.shape)
    def overwrite():
        buf=fft.rfftn(rho)
        buf*=w
        return fft.irfftn(buf,s=rho.shape,overwrite_x=True)
    def half():
        buf=fft.rfft(rho,axis=2)
        buf=fft.fftn(buf,axes=(0,1),overwrite_x=True)
        buf*=w
        return fft.irfftn(buf,s=rho.shape,overwrite_x=True)
    compare(label,'FFT.filter',dict(copy=real, inPlace=overwrite, separated=half,
            numpy=lambda:np.fft.irfftn(np.fft.rfftn(rho)*w,s=rho.shape,axes=(0,1,2))),
            results,repeats)
    for a in (rho,rng.random(rho.shape)):
        label2=label if a is rho else 'irregular'+str(n)
        def compressed():
            rows,counts=np.unique(a.reshape(-1,n),axis=0,return_counts=True)
            return counts@rows
        compare(label2,'Z.projection',dict(dense=lambda:a.sum(axis=(0,1)),
                unique=compressed, einsum=lambda:np.einsum('ijk->k',a),
                cachedPrefix=lambda:np.cumsum(a.reshape(-1,n),axis=0)[-1]),results,repeats)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path)
    parser.add_argument('--repeats',type=int,default=7)
    arg=parser.parse_args()
    assert arg.repeats>=3
    results=[]
    for label,atoms,basis,spin in [('H2O','O 0 0 0;H 0 .756 .586;H 0 -.756 .586','sto-3g',0),
                                   ('N2','N 0 0 0;N 0 0 1.098','cc-pvdz',0),
                                   ('NO','N 0 0 0;O 0 0 1.15','cc-pvdz',1)]:
        rho=molecule(label,atoms,basis,spin,results,arg.repeats)
        xc_trials(label,np.ascontiguousarray(rho),results,arg.repeats)
    for n in [19,35]:
        periodic(n,results,arg.repeats)
    report={'hardware':platform.machine(),'numpy':np.__version__,'scipy':scipy.__version__,
            'pyscf':pyscf.__version__,'repeats':arg.repeats,'tests':results}
    if arg.output:
        arg.output.write_text(json.dumps(report,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(sum(len(x['methods'])-1 for x in results),'comparisons')
    assert all(v['ok'] for x in results for v in x['methods'].values())


if __name__=='__main__':
    main()
