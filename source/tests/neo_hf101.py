"""Coupled molecular NEO-HF tests. Input setup through the final density profile."""
import argparse
from pathlib import Path
import os,runpy,time,json
from unittest.mock import patch
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_THREAD_LIMIT'):
    os.environ[key]='1'
import numpy as np
from pyscf import gto,scf,lib
lib.num_threads(1)
root=Path(__file__).resolve().parents[1]
new=runpy.run_path(str(root/'bridge/multicomponent.py'))

def run(api,key,iso,basis,*,state=None):
    xyz,sites={
        'water':('O 0 0 0; H 0 .757 .586; H 0 -.757 .586',(2,3)),
        'bent':('O .07 0 0; H 0 .774 .586; H .04 -.744 .61',(2,3)),
        'LiH':('Li 0 0 0; H 0 0 1.6',(2,)),
        'HF':('F 0 0 0; H 0 0 .917',(2,)),
    }[key]
    spec=dict(kind='NEO-HF',nuclei=[dict(atom=i,isotope=iso) for i in sites])
    m=gto.M(atom=xyz,basis=basis,verbose=0,max_memory=1024)
    f=scf.RHF(m)
    f.chkfile=None
    f.conv_tol=1e-11
    f.max_cycle=100
    api['prepare_packed'](f,spec)
    f.kernel()
    assert f.converged
    t=time.perf_counter()
    out=api['calculate'](m,f,spec,state)
    elapsed=time.perf_counter()-t
    last=out['trace'][-1]
    assert out['converged'] and last['nuclearResidual']<1e-7
    assert abs(sum(out['components'].values())-out['energyHa'])<1e-8
    if last.get('stage')=='full-verification':
        assert last['electronicGradient']<1e-8 and last['nuclearResidual']<1e-8
        assert last['deltaDensity']<1e-8
    return out,elapsed

def diffs(a,b):
    da=[k['densityAO'] for k in a['nuclei']]
    db=[k['densityAO'] for k in b['nuclei']]
    err=np.array([abs(a['energyHa']-b['energyHa']),
                  np.max(np.abs(np.subtract(da,db))),
                  max(abs(u['rmsA']-v['rmsA']) for u,v in zip(a['nuclei'],b['nuclei'])),
                  max(abs(u['normalization']-1) for u in b['nuclei'])])
    assert np.all(err<[1e-10,1e-6,1e-8,1e-10]),err
    return err

def checks():
    m=gto.M(atom='O .07 0 0; H 0 .774 .586; H .04 -.744 .61',basis='6-31g',verbose=0)
    p=new['nucleus'](m,1,'H',[0])['mol']
    rng=np.random.default_rng(303)
    a,b=new['pair'](m,p),new['pair'](m,p,True)
    assert b.operator.size<a.size
    for op,size in [('left',p.nao),('right',m.nao)]:
        d=rng.normal(size=(size,size))
        np.testing.assert_allclose(new[op](a,d),new[op](b,d),rtol=0,atol=1e-13)
    with patch.dict(os.environ,AETHER_JOINT_NEO='on',AETHER_PACKED_MIXED='on'):
        original=new['_joint_seed']
        def spoil(*args):
            de,dp,info=original(*args)
            info['energyHa']+=.1
            return de,dp,info
        with patch.dict(new['mean_field'].__globals__,_joint_seed=spoil):
            fallback,_=run(new,'water','H','sto-3g')
        assert not fallback['trace'][0].get('stage')
        assert not fallback['trace'][-1].get('packedMixed')
        state={}
        result,_=run(new,'water','H','sto-3g',state=state)
        assert result['trace'][-1].get('stage')=='full-verification'
        assert all(isinstance(p['eri'],np.ndarray) for p in state['ps'])
        diffs(fallback,result)
    print('Pair layout, full-state contract, verification and rollback OK',flush=True)

def paired(old,key,iso,basis,repeats):
    full=[[],[]]
    solver=[[],[]]
    peak=np.zeros(4)
    for j in range(-1,repeats):
        data=[None,None]
        for i in [j%2,1-j%2]:
            start=time.perf_counter()
            row,t=run((old,new)[i],key,iso,basis)
            end=time.perf_counter()-start
            data[i]=row
            if j>=0:
                full[i].append(end*1000)
                solver[i].append(t*1000)
        peak=np.maximum(peak,diffs(*data))
    a,b=[np.median(values,axis=1) for values in (full,solver)]
    print(key,iso,basis,'whole',a,a[0]/a[1],'coupled',b,b[0]/b[1],
          peak,'joint',data[1]['trace'][0].get('jointSteps'),flush=True)
    return dict(case=key,isotope=iso,basis=basis,wallMs=full,coupledMs=solver,
                medianMs=a.tolist(),ratio=a[0]/a[1],coupledMedianMs=b.tolist(),
                coupledRatio=b[0]/b[1],deltas=peak.tolist(),
                energies=[r['energyHa'] for r in data],
                previousSCFs=len(data[0]['trace']),trace=data[1]['trace'])

def screen(old,key,iso,basis,n):
    med={}
    methods=['previous','joint','pairs']
    rows={}
    ref=run(old,key,iso,basis)[0]
    for kind in methods:
        times=[]
        err=np.zeros(4)
        stopped=False
        with patch.dict(os.environ,AETHER_JOINT_NEO='on' if kind in ('joint','both') else 'off',
                        AETHER_PACKED_MIXED='on' if kind in ('pairs','both') else 'off'):
            for _ in range(n):
                t=time.perf_counter()
                out,_=run(old if kind=='previous' else new,key,iso,basis)
                times.append(1000*(time.perf_counter()-t))
                err=np.maximum(err,diffs(ref,out))
                if kind!='previous' and np.median(times)>med['previous']:
                    stopped=True
                    break
        med[kind]=np.median(times)
        rows[kind]=dict(ms=times,stopped=stopped,ratio=med['previous']/med[kind],deltas=err.tolist())
        if kind=='pairs' and not stopped and not rows['joint']['stopped']:
            methods.append('both')
    print(key,iso,basis,[(k,round(r['ratio'],2),len(r['ms'])) for k,r in rows.items()],flush=True)
    return dict(case=key,isotope=iso,basis=basis,screen=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--previous',type=Path)
    p.add_argument('--screen',action='store_true')
    p.add_argument('--repeats',type=int,default=5)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    checks()
    if args.previous:
        old=runpy.run_path(str(args.previous/'multicomponent.py'))
        tasks=[(key,i,basis) for key,basis in [('water','sto-3g'),('water','6-31g'),
               ('water','cc-pvdz'),('LiH','6-31g'),('HF','6-31g'),('bent','6-31g')] for i in ('H','D')]
        records=[]
        for args0 in tasks:
            records.append((screen if args.screen else paired)(old,*args0,args.repeats))
            if args.output:
                args.output.write_text(json.dumps(records,indent=2)+'\n',encoding='utf8')
