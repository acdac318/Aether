"""End-to-end HF validation and early rejection search, v100 baseline.

Run with AETHER_RUST_LIBRARY set to the current native library.
python tests/hf101.py --previous work/speed100/main/source/bridge --repeats 8
"""
import argparse
import itertools
import json
from pathlib import Path
import runpy
import time
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
bench=runpy.run_path(str(ROOT/'tests/hf_speed_100.py'))
api=bench['current']
make=bench['solver']
globals_=api['solve'].__globals__
import numpy as np
from pyscf import gto,scf


def safety():
    rng=np.random.default_rng(1234)
    native=api['_hf_native']()
    print('Native extrapolation and spin packing',tuple(map(bool,native)),flush=True)
    for n in (10,14,19,28,34,41):
        p=n*(n+1)//2
        eri=rng.standard_normal(p*(p+1)//2)
        with patch.dict(globals_,_hf_native=lambda:(None,None)):
            base=api['_compact_hf'](eri,n,True)
            m0=api['Mixer'](8)
        fast=api['_compact_hf'](eri,n,True)
        m1=api['Mixer'](8)
        for step in range(12):
            dm=rng.standard_normal((2,n,n))
            if step%3==2:
                dm=dm[::-1]
            a,b=base(None,dm),fast(None,dm)
            np.testing.assert_array_equal(a,b)
            assert a.strides==b.strides
            residual=rng.standard_normal(dm.size)
            kind='diverging' if step==9 else 'contracting'
            old=m0.update(a,residual,kind)
            new=m1.update(b,residual,kind)
            assert old[1]==new[1]
            np.testing.assert_array_equal(old[0],new[0])
    for key in ('N2','NO','O2','water','water-min','LiH'):
        f=make(key)
        result=api['solve'](f,target='reference')[2]
        assert result['compactHFLoop'] and result['converged']
        assert result['trace'][-1]['verification']
        assert np.isfinite(f.mo_coeff).all()
        assert 'get_veff' not in vars(f) and 'get_fock' not in vars(f)
        check={}
        assert api['verify_rebuild'](f,check,1e-12,1e-7), (key,check)
    # Labeled, differently oriented and moved geometries must always reproject.
    for symbol in ('C','N','O','F'):
        for d in (1.04,1.12):
            m=gto.M(atom=f'{symbol}1 0 0 -.31; {symbol}2 .14 0 {d}',
                    basis='6-31g',verbose=0)
            f=scf.RHF(m)
            s=f.get_ovlp()
            np.testing.assert_array_equal(api['_indexed_minao'](f,(s,f.check_linear_dependency(s))),
                                          f.get_init_guess())
    for kind in ('hook','explicit','checkpoint','search'):
        f=make('water-min')
        args={'target':'reference'}
        if kind=='hook':
            f.get_occ=f.get_occ
        elif kind=='explicit':
            args['initial']=f.get_init_guess()
        elif kind=='checkpoint':
            # Check eligibility, without creating a checkpoint.
            f.chkfile='nonexistent-test-checkpoint'
            assert api['_hf_metric'](f,object()) is None
            continue
        else:
            args['mode']='search'
        assert not api['solve'](f,**args)[2]['compactHFLoop']
    f=make('NO')
    f.max_cycle=1
    report=api['solve'](f,target='reference')[2]
    assert not report['converged'] and report['cycles']==1 and not report['trace'][-1]['verification']
    print('HF101 validation OK',flush=True)


def screen(old,key,repeats,vertical=False):
    """A=normalized seed, B=metric and compact loop, C=Rust transforms.

    Measure the previous solver, screen the singles, then combine all surviving
    singles. Each measurement starts without ERIs, orbitals or geometry-specific
    data. Explicit prior bridge is trusted. This screen is not a speed claim.
    """
    names=['previous','A','B']
    if key not in ('water-min','LiH'):
        names.append('C')
    singles=names[1:]
    elapsed={name:[] for name in names}
    cpu={name:[] for name in names}
    errors=np.zeros(4)
    reference=None
    status={}
    for label in names:
        elapsed[label]=[]
        cpu[label]=[]
        previous=label=='previous'
        status[label]='standard' if previous else 'survived'
        for batch in range(-1 if previous else 0,repeats):
            flags={} if previous else {
                '_indexed_minao':api['_indexed_minao'] if 'A' in label else lambda mf,*_:old['_indexed_minao'](mf),
                '_hf_metric':api['_hf_metric'] if 'B' in label else lambda *_:None,
                '_hf_native':api['_hf_native'] if 'C' in label else lambda:(None,None)
            }
            jobs=[make(key,q,q) for q in range(3)] if vertical else [make(key)]
            with patch.dict(globals_,flags):
                solver=old if previous else api
                opts={'pair_workspace':solver['PairWorkspace']()} if vertical else {}
                t=time.process_time()
                start=time.perf_counter()
                reports=[solver['solve'](mf,target='reference',**opts)[2] for mf in jobs]
                dt=time.perf_counter()-start
                cpu_s=time.process_time()-t
            if batch>=0:
                elapsed[label].append(1e3*dt)
                cpu[label].append(1e3*cpu_s)
            assert all(r['converged'] and r['trace'][-1]['verification'] for r in reports)
            assert all(r['energyToleranceHa']==1e-12 and r['gradientTolerance']==1e-7 for r in reports)
            value=(np.array([r['energyHa'] for r in reports]),
                   np.concatenate([f.make_rdm1().ravel() for f in jobs]),
                   np.array([r['spinSquare'] or 0. for r in reports]),
                   np.array([row['gradient'] for r in reports for row in r['trace']]))
            actual=([r['cycles'] for r in reports],[r['warnings'] for r in reports])
            if reference is None:
                reference=value
                state=actual
            assert state==actual
            errors=np.maximum(errors,[np.max(np.abs(a-b)) for a,b in zip(reference,value)])
            if not previous and np.median(elapsed[label])>standard:
                status[label]='stopped'
                break
        if previous:
            standard=float(np.median(elapsed[label]))
        if label==singles[-1]:
            eligible=[k for k in singles if status[k]=='survived']
            for size in range(2,len(eligible)+1):
                names.extend(''.join(t) for t in itertools.combinations(eligible,size))
    if np.any(errors>[1e-12,1e-10,1e-10,1e-10]):
        raise ValueError((key,errors))
    med={k:float(np.median(v)) for k,v in elapsed.items()}
    ratios={k:med['previous']/v for k,v in med.items()}
    print(key,state,errors,status,{k:round(v,3) for k,v in ratios.items()},flush=True)
    return dict(case=key,series=vertical,cycles=state[0],warnings=state[1],deltas=errors.tolist(),
                ms=elapsed,cpuMs=cpu,medianMs=med,speedup=ratios,status=status)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--previous',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--repeats',type=int,default=9)
    opts=parser.parse_args()
    safety()
    if opts.previous:
        if not all(api['_hf_native']()):
            raise RuntimeError('Select a current Rust build for option C')
        old=runpy.run_path(str(opts.previous/'aether_scf.py'))
        records=[screen(old,key,opts.repeats,True) for key in ('N2','water')]
        records+=[screen(old,key,opts.repeats) for key in ('N2','NO','O2','water','water-min','LiH')]
        if opts.output:
            opts.output.write_text(json.dumps(records,indent=2)+'\n',encoding='utf8')
