"""H/D pair at a fixed geometry. Time the reference once per pair for both paths."""
import argparse, json, os, runpy, time
from pathlib import Path
from unittest.mock import patch, Mock
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from pyscf import gto,scf,lib
lib.num_threads(1)
ROOT=Path(__file__).resolve().parents[1]
study=runpy.run_path(str(ROOT/'bridge/isotope_pcet.py'))
engine=runpy.run_path(str(ROOT/'bridge/multicomponent.py'))
diff=runpy.run_path(str(ROOT/'tests/neo_hf101.py'))['diffs']
water=[dict(el=el,x=0.,y=y,z=z) for el,y,z in [('O',0.,0.),('H',.757,.586),('H',-.757,.586)]]
ammonia=[dict(el=el,x=x,y=y,z=z) for el,x,y,z in [('N',0,0,0),('H',0,.9377,-.3816),
    ('H',.8121,-.46885,-.3816),('H',-.8121,-.46885,-.3816)]]

def pair(api,atoms,basis,shared):
    mol=gto.M(atom=[(a['el'],[a[k] for k in 'xyz']) for a in atoms],basis=basis,verbose=0,max_memory=1024)
    ref=scf.RHF(mol)
    ref.chkfile=None
    ref.conv_tol=1.e-11
    ref.max_cycle=100
    ref.kernel()
    assert ref.converged
    sites=list(range(2,len(atoms)+1))
    if shared:
        with patch.dict(study['_neo'].__globals__,_engine=lambda name:api):
            return study['_neo'](mol,ref,sites,100,[],float('inf'))
    return {s:api['calculate'](mol,ref,dict(kind='NEO-HF',nuclei=[dict(atom=i,isotope=s) for i in sites],maxCycle=100))
            for s in ('H','D')}

def compare(a,b):
    return np.max([diff(a[s],b[s]) for s in ('H','D')],axis=0)

def check():
    inp=dict(atoms=water,sites=[2,3],basis='sto-3g',optimize=False,harmonic=False)
    result=study['calculate'](inp)
    assert 'harmonic' not in result and result['neo']['H']['converged'] and result['neo']['D']['converged']
    api=engine['mean_field'].__globals__
    with patch.dict(api,_pack_rhf=Mock(wraps=api['_pack_rhf'])):
        other=pair(engine,water,'sto-3g',True)
        assert api['_pack_rhf'].call_count==1
    assert np.max(compare(result['neo'],other))<1.e-10
    assert np.max(compare(other,pair(engine,water,'sto-3g',False)))<1.e-10
    for bad in [dict(neo=False),dict(harmonic='false')]:
        try:study['calculate']({**inp,**bad})
        except ValueError:continue
        raise AssertionError('invalid options')
    print('Shared packing and density accounting OK',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--previous',type=Path)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    check()
    if args.previous:
        prev=runpy.run_path(str(args.previous/'multicomponent.py'))
        rows=[]
        for name,atoms,basis in [('water',water,'6-31g'),('ammonia',ammonia,'sto-3g'),('ammonia',ammonia,'6-31g')]:
            timings=[[],[]]
            err=np.zeros(4)
            for i in range(-1,5):
                out=[None,None]
                for j in ((0,1) if i%2==0 else (1,0)):
                    start=time.perf_counter()
                    out[j]=pair(engine if j else prev,atoms,basis,bool(j))
                    if i>=0:timings[j].append(1.e3*(time.perf_counter()-start))
                err=np.maximum(err,compare(*out))
                if i>=0 and np.median(timings[1])>np.median(timings[0]):break
            med=np.median(timings,axis=1)
            rows.append(dict(case=name,basis=basis,isotope='HD',wallMs=timings,medianMs=med.tolist(),
                ratio=med[0]/med[1],deltas=err.tolist(),stopped=bool(med[1]>med[0]),
                trace=[out[1][s]['trace'][0] for s in ('H','D')]))
            print(name,basis,med,rows[-1]['ratio'],err,flush=True)
            if args.output:args.output.write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
