"""Exact SCF regression and optional paired benchmarks against a prior bridge.

python tests/hf_speed_100.py
python tests/hf_speed_100.py --previous previous/bridge --repeats 6
"""
import argparse
import json
import os
from pathlib import Path
import runpy
import time
import unittest
from unittest.mock import patch

for key in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'

import numpy as np
from pyscf import gto,scf,dft,lib

ROOT=Path(__file__).resolve().parents[1]
current=runpy.run_path(str(ROOT/'bridge'/'aether_scf.py'))
cases={
    'water-min': ('O 0 0 0; H 0 .756 .586; H 0 -.756 .586','sto-3g',0),
    'LiH': ('Li 0 0 0; H 0 0 1.6','sto-3g',0),
    'water': ('O 0 0 0; H 0 .756 .586; H 0 -.756 .586','cc-pvdz',0),
    'N2': ('N 0 0 0; N 0 0 1.098','cc-pvdz',0),
    'NO': ('N 0 0 0; O 0 0 1.15','cc-pvdz',1),
    'O2': ('O 0 0 0; O 0 0 1.21','cc-pvdz',2),
}

def solver(key='water',charge=0,spin=None):
    xyz,basis,default=cases[key]
    spin=default if spin is None else spin
    m=gto.M(atom=xyz,charge=charge,spin=spin,basis=basis,verbose=0,max_memory=1024)
    f=(scf.UHF if spin else scf.RHF)(m)
    f.chkfile=None
    f.max_cycle=100
    f.conv_tol=1.e-11
    return f


class Checks(unittest.TestCase):
    def test_indexed_seed(self):
        for z in range(1,19):
            m=gto.M(atom=f'{gto.mole._symbol(z)}1 0 0 0',basis='sto-3g',charge=z%2,verbose=0)
            f=scf.RHF(m)
            dm=current['_indexed_minao'](f)
            if z==4 and dm is None:
                # Some ANO-RCC tables list two D shells before F.
                # A noncanonical ordering must stay on the reference path.
                self.assertNotEqual([s[0] for s in gto.basis.load('ano','Be')[:4]],[0,1,2,3])
                continue
            self.assertIsNotNone(dm)
            ref=f.get_init_guess()
            for lhs,rhs in ((dm,ref),(dm.mo_coeff,ref.mo_coeff),(dm.mo_occ,ref.mo_occ)):
                np.testing.assert_array_equal(lhs,rhs)
        m=solver('water-min').mol
        for f in (scf.UHF(m),dft.RKS(m),dft.UKS(m),solver('NO')):
            np.testing.assert_array_equal(current['_indexed_minao'](f),f.get_init_guess())

    def test_unsupported(self):
        f=solver('water-min')
        f.init_guess='hcore'
        self.assertIsNone(current['_indexed_minao'](f))
        f.init_guess='minao'
        f.get_init_guess=lambda *args: None
        self.assertIsNone(current['_indexed_minao'](f))
        f=scf.RHF(gto.M(atom='H 0 0 0; H 0 0 .75; ghost-H 0 0 2',basis='sto-3g',verbose=0))
        self.assertIsNone(current['_indexed_minao'](f))

    def test_packed_exchange(self):
        rng=np.random.default_rng(9)
        for n in (1,5,12,26):
            p=n*(n+1)//2
            eri=rng.normal(size=p*(p+1)//2)
            eri.setflags(write=False)
            args=(eri,n,*np.tril_indices(n),lib.square_mat_in_trilu_indices(n))
            with patch.dict(os.environ,AETHER_RUST='0'):
                ref=current['_triangular_exchange'](*args)
            np.testing.assert_array_equal(ref,current['_triangular_exchange'](*args))

    def test_ev(self):
        f=solver()
        x=f.check_linear_dependency(f.get_ovlp())
        for y in (x,x[:,:-1]):
            h=f.get_hcore()
            a=f._eigh(h,None,x=y)
            b=current['_real_eigh'](f._eigh)(h,None,x=y)
            for lhs,rhs in zip(a,b):
                np.testing.assert_array_equal(lhs,rhs)
        bad=f.get_hcore()
        bad[0,0]=np.nan
        with self.assertRaises(ValueError):
            current['_real_eigh'](f._eigh)(bad,None,x=x)

    def test_vwn_guards(self):
        m=solver('water-min').mol
        cases=[dft.UKS(m,xc='lda,vwn'),dft.RKS(m,xc='pbe'),dft.RKS(m,xc='lda,vwn3'),
               dft.RKS(m,xc='lda,vwn').density_fit(),dft.RKS(m,xc='lda,vwn')]
        cases[-1]._numint.eval_xc1=lambda *args: None
        for mf in cases:
            adapter=current['GridCache'](mf)
            self.assertIsNone(adapter.vwn_original)
            adapter.release()
        for xc in ('lda,vwn','LDA,VWN5'):
            mf=dft.RKS(m,xc=xc)
            with patch.dict(os.environ,AETHER_RUST_XC='off'):
                c=current['GridCache'](mf)
                self.assertIsNone(c.vwn_original)
                c.release()
            with patch.dict(os.environ,AETHER_RUST_XC='on'):
                c=current['GridCache'](mf)
                self.assertIsNotNone(c.vwn_original)
                for spin,deriv,size in [(0,1,50),(1,1,5000),(0,2,5000),(0,1,5000)]:
                    rho=np.linspace(1e-16,5,size)
                    if spin:
                        rho=np.stack([rho,rho*.7])
                    def read(ni):
                        return ni.eval_xc_eff(xc,rho,deriv=deriv,xctype='LDA',spin=spin)
                    for a,b in zip(read(c.ni),read(mf._numint)):
                        if a is not None:
                            np.testing.assert_allclose(a,b,rtol=1.e-13,atol=1.e-15)
                self.assertLessEqual(c.vwn_blocks,1)
                c.release()
                self.assertNotIn('eval_xc_eff',vars(c.ni))

    def test_rks_vwn(self):
        records=[]
        for choice in ('off','on'):
            mf=dft.RKS(solver('water-min').mol,xc='lda,vwn')
            mf.grids.level=1
            mf.chkfile=None
            ni=mf._numint
            with patch.dict(os.environ,AETHER_RUST_XC=choice):
                _,_,r=current['solve'](mf,target='reference')
            self.assertIs(mf._numint,ni)
            self.assertTrue(r['converged'])
            records.append((r,mf.make_rdm1()))
        (a,x),(b,y)=records
        self.assertEqual(a['rustVwnBlocks'],0)
        self.assertEqual(a['cycles'],b['cycles'])
        self.assertLess(abs(a['energyHa']-b['energyHa']),1e-11)
        np.testing.assert_allclose(x,y,rtol=0,atol=1e-9)

    def test_rank(self):
        v=np.array([[1.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        self.assertEqual(current['Mixer']._independent(v@v.T),[0,2,3])
        self.assertEqual(current['Mixer']._independent(np.eye(8)),list(range(8)))

    def test_workspace(self):
        cache=current['PairWorkspace']()
        def trial(mf,expected):
            a=current['solve'](mf,target='reference',pair_workspace=cache)[2]
            self.assertEqual(a['reusedPairWorkspace'],expected)
            self.assertTrue(a['converged'])
            self.assertNotIn('_eigh',mf.__dict__)
            return a
        first=solver('water-min')
        r=trial(first,False)
        first._eri.fill(0.)
        self.assertEqual(r['energyHa'],trial(solver('water-min'),True)['energyHa'])
        trial(solver('water-min',1,1),True)
        diff=solver('water-min')
        diff.mol.set_geom_('O 0 0 0; H 0 .756 .586; H 0 -.756 .587',inplace=True)
        trial(diff,False)
        trial(solver('water'),False)
        self.assertIsNone(cache.prepare(solver().density_fit())[0])
        self.assertIsNone(current['PairWorkspace'](max_bytes=64).prepare(solver())[0])


def branch(api,key,series):
    opts={}
    if series and 'PairWorkspace' in api:
        opts['pair_workspace']=api['PairWorkspace']()
    jobs=[solver(key,q,q) for q in (0,1,2)] if series else [solver(key)]
    cpu=time.process_time()
    start=time.perf_counter()
    reports=[api['solve'](job,target='reference',**opts)[2] for job in jobs]
    elapsed=time.perf_counter()-start
    cores=time.process_time()-cpu
    for a in reports:
        if not (a['converged'] and a['trace'][-1]['verification'] and a['packedPairs']):
            raise RuntimeError('Final verification failed')
    return (elapsed*1000,cores*1000),reports,[job.make_rdm1() for job in jobs]


def benchmark(old,key,series,repeats):
    samples=[[],[]]
    peak=np.zeros(3)
    for i in range(-1,repeats):
        branch_results=[None,None]
        for lane in (i%2,1-i%2):
            measure,reports,dm=branch((old,current)[lane],key,series)
            branch_results[lane]=(reports,dm)
            if i>=0:
                samples[lane].append(measure)
        (a,d),(b,g)=branch_results
        for lhs,rhs,x,y in zip(a,b,d,g):
            for name in ('cycles','warnings','energyToleranceHa','gradientTolerance'):
                if lhs[name]!=rhs[name]:
                    raise ValueError(f'State changed {key} {name}')
            delta=[abs(lhs['energyHa']-rhs['energyHa']),np.max(abs(x-y)),
                   abs((lhs['spinSquare'] or 0.)-(rhs['spinSquare'] or 0.))]
            peak=np.maximum(peak,delta)
    if np.any(peak>[1e-10,1e-7,1e-8]):
        raise ValueError('Density, energy or spin changed')
    wall,cpu=np.asarray(samples).transpose(2,0,1)
    before,after=np.median(wall,axis=1)
    return dict(case=key,series=series,ms=wall.tolist(),cpuMs=cpu.tolist(),medianMs=[before,after],
                ratio=before/after,cycles=[a['cycles'] for a in b],deltas=peak.tolist(),
                reused=[a['reusedPairWorkspace'] for a in b])


def stages(previous,repeats):
    """Contrast reuse and compression on fixed inputs before timing whole solves."""
    mf=solver('N2')
    n=mf.mol.nao_nr()
    tr=np.tril_indices(n)
    eri=mf.mol.intor('int2e',aosym='s8')
    packed=(eri,n,*tr,lib.square_mat_in_trilu_indices(n))
    rng=np.random.default_rng(18)
    trial=rng.normal(size=(n,n))
    dm=trial+trial.T
    c=previous['_pair_maps'](eri,n,False)[0]
    weights=np.where(tr[0]==tr[1],1.,2.)
    def square():
        return (c@(weights*dm[tr]))[packed[-1]]
    mf._eri=eri
    contract=current['packed_rhf'](mf)
    def compact():
        return contract(mf.mol,dm)
    x=mf.check_linear_dependency(mf.get_ovlp())
    lapack=current['_real_eigh'](mf._eigh)
    guess=solver('water')
    def cold():
        current['_atomic_seed'].cache_clear()
        return current['_indexed_minao'](guess)
    def mixer(api):
        hist=api['Mixer'](8)
        for err in errors:
            _,keep=hist.update(dm,err,'contracting')
        return keep
    def compare(label,first,last,k):
        a,b=first(),last()
        diff=float(np.max(np.abs(np.asarray(a)-b)))
        if diff>1e-10:
            raise ValueError(label)
        samples=[[],[]]
        for i in range(repeats):
            for lane in (i%2,1-i%2):
                run=(first,last)[lane]
                t=time.perf_counter()
                for _ in range(k):
                    run()
                samples[lane].append((time.perf_counter()-t)*1e6/k)
        before,after=np.median(samples,axis=1)
        print(label,round(before,2),round(after,2),round(before/after,3),diff,flush=True)
        return dict(stage=label,sampleUs=samples,batch=k,ratio=before/after,delta=diff)
    def fast():
        return current['_indexed_minao'](guess)
    rows=[compare('MINAO cold',guess.get_init_guess,cold,1),
          compare('MINAO reuse',guess.get_init_guess,fast,1),
          compare('exchange assembly',lambda:previous['_triangular_exchange'](*packed),
                  lambda:current['_triangular_exchange'](*packed),3),
          compare('RHF dense vs compact',square,compact,40),
          compare('LAPACK query',lambda:mf._eigh(dm,None,x=x)[1],lambda:lapack(dm,None,x=x)[1],25)]
    for what,errors in [('DIIS independent',rng.normal(size=(8,n*n))),
                        ('DIIS collinear',np.repeat(dm.reshape(1,-1),8,axis=0))]:
        rows.append(compare(what,lambda:mixer(previous),lambda:mixer(current),3))
    return rows


def vwn_benchmark(repeats):
    """Time just the choice of XC evaluation inside full Aether RKS solves."""
    records=[]
    for key,level in [('water-min',0),('water-min',1),('LiH',1),('water-min',2),('N2',1)]:
        runs=[[],[]]
        error=[0.,0.]
        for j in range(-1,repeats):
            result=[None,None]
            for k in [j%2,1-j%2]:
                f=dft.RKS(solver(key).mol,xc='lda,vwn')
                f.max_cycle=100
                f.grids.level=level
                f.chkfile=None
                with patch.dict(os.environ,AETHER_RUST_XC='on' if k else 'off'):
                    start=time.perf_counter()
                    _,_,report=current['solve'](f,target='reference')
                    elapsed=1000*(time.perf_counter()-start)
                if j>=0:
                    runs[k].append(elapsed)
                result[k]=f.e_tot,f.make_rdm1(),report
                if not report['converged']:
                    raise RuntimeError('RKS failed verification')
            (e0,x,r0),(e1,y,r1)=result
            if r0['cycles']!=r1['cycles'] or r0['warnings']!=r1['warnings']:
                raise ValueError('Check state')
            error=np.maximum(error,[abs(e0-e1),np.max(abs(x-y))])
        if np.any(error>[1e-10,1e-8]):
            raise ValueError('RKS energy or density changed')
        before,after=np.median(runs,axis=1)
        blocks=r1['rustVwnBlocks']
        print(key,level,blocks,before,after,before/after,error,flush=True)
        records.append(dict(case=key,level=level,points=int(f.grids.size),blocks=blocks,ms=runs,
                            ratio=before/after,errors=error.tolist()))
    return records

if __name__=='__main__':
    lib.num_threads(1)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--previous',type=Path)
    parser.add_argument('--repeats',type=int,default=6)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--stages',action='store_true')
    parser.add_argument('--vwn',action='store_true')
    args=parser.parse_args()
    if args.vwn:
        rows=vwn_benchmark(args.repeats)
        if args.output:
            args.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        raise SystemExit(0)
    if not args.previous:
        unittest.main(argv=[__file__])
    if args.repeats<1:
        parser.error('Positive repeats required')
    old=runpy.run_path(str(args.previous/'aether_scf.py'))
    if args.stages:
        rows=stages(old,args.repeats)
        if args.output:
            args.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        raise SystemExit(0)
    data=[]
    for series,keys in ((False,cases),(True,['water','N2'])):
        for key in keys:
            r=benchmark(old,key,series,args.repeats)
            data.append(r)
            print(key,series,r['medianMs'],r['ratio'],r['cycles'],r['deltas'],flush=True)
    if args.output:
        args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')

