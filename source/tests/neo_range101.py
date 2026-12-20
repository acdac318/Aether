"""Whole-solve screening for extending the molecular NEO predictor beyond 32 AOs."""
import argparse, runpy, time, json
from pathlib import Path
from statistics import median
ROOT=Path(__file__).resolve().parents[1]
tools=runpy.run_path(str(ROOT/'tests/neo_hf101.py'))
gto=tools['gto']
scf=tools['scf']

def run(api,geometry,basis,sites,iso):
    start=time.perf_counter()
    mol=gto.M(atom=geometry,basis=basis,verbose=0,max_memory=1024)
    mf=scf.RHF(mol)
    mf.chkfile=None
    mf.conv_tol=1e-11
    mf.max_cycle=100
    mf.kernel()
    assert mf.converged and 32<mol.nao<60
    result=api['calculate'](mol,mf,dict(kind='NEO-HF',nuclei=[dict(atom=i,isotope=iso) for i in sites]))
    ms=1000*(time.perf_counter()-start)
    assert result['converged'] and result['trace'][-1]['nuclearResidual']<1e-7
    return result,ms,mol.nao

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--previous',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--dimer-only',action='store_true')
    args=p.parse_args()
    base=runpy.run_path(str(args.previous/'multicomponent.py'))
    new=tools['new']
    np=tools['np']
    water='O 0 0 0; H 0 .757 .586; H 0 -.757 .586'
    dimer='O 0 0 0; H 0 0 .96; H 0 .93 -.24; O 0 0 2.90; H .76 0 3.49; H -.76 0 3.49'
    rows=[]
    for name,xyz,basis,sites in [('water',water,'cc-pvtz',(2,3)), ('water dimer',dimer,'cc-pvdz',(2,3,5,6)),
                                ('HF','F 0 0 0; H 0 0 .917','cc-pvtz',(2,))]:
        if args.dimer_only and name!='water dimer':
            continue
        for iso in ['H','D']:
            ref=run(base,xyz,basis,sites,iso)
            control=[run(base,xyz,basis,sites,iso)[1] for _ in range(3)]
            cutoff=median(control)
            times=[]
            err=np.zeros(4)
            for _ in range(3):
                result,ms,n=run(new,xyz,basis,sites,iso)
                times.append(ms)
                err=np.maximum(err,tools['diffs'](ref[0],result))
                if median(times)>cutoff:break
            t=result['trace']
            verified=t[-1].get('stage')=='full-verification'
            if verified:assert max(t[-1][k] for k in ('nuclearResidual','electronicGradient','deltaDensity'))<1e-8
            rows.append(dict(case=name,basis=basis,isotope=iso,nao=n,sites=sites,verified=verified,
                medianMs=[cutoff,median(times)],wallMs=[control,times],deltas=err.tolist(),
                stopped=median(times)>cutoff,trace=t))
            print(name,basis,iso,n,'speed',round(cutoff/median(times),2),'joint',verified,'errors',err,flush=True)
            args.output.write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
