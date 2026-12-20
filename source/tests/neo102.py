"""Time independent Python NEO-HF calls, and H/D scans. No fit or persistent job cache.
The baseline is a trusted public checkout at the stated commit. Pass its source/bridge.
"""
from pathlib import Path
import argparse, sys, os, runpy, json, statistics, time, platform
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
root=Path(__file__).resolve().parents[1]
if (root/'python/src/aether_research').is_dir():
    sys.path.insert(0,str(root/'python/src'))
import aether_research as ae
import numpy as np
from pyscf import __version__ as pyscf_version
def xyz(txt):
    return [dict(el=s,x=float(x),y=float(y),z=float(z)) for s,x,y,z in (line.split() for line in txt.split(';'))]
water=xyz('O 0 0 0;H 0 .757 .586;H 0 -.757 .586')
dimer=xyz('O 0 0 0;H 0 0 .96;H 0 .93 -.24;O 0 0 2.90;H .76 0 3.49;H -.76 0 3.49')
# Approximate coplanar enol, not optimized. Only the bridging H moves.
def enol(offset):
    return xyz('O -1.24 1.24 0;C -1.2 0 0;C 0 -.72 0;C 1.2 0 0;O 1.24 1.3 0;H %s 1.38 0;H -2.13 -.53 0;H 0 -1.81 0;H 2.13 -.53 0'%offset)
systems={'water':(water,[2,3]),'LiH':(xyz('Li 0 0 0;H 0 0 1.6'),[2]),
         'HF':(xyz('F 0 0 0;H 0 0 .917'),[2]),'dimer':(dimer,[2]),'enol':(enol(-.23),[6])}

def call(backend,atoms,sites,basis,iso,mode,threads=1,memory=1024):
    job=dict(kind='NEO-HF',nuclei=[dict(atom=i,isotope=iso) for i in sites],atoms=atoms,
             basis=basis,nuclearMixer=mode,memoryMB=memory,cores=threads)
    start=time.perf_counter()
    res=backend(job)
    elapsed=1000*(time.perf_counter()-start)
    assert res['converged'] and res['trace'][-1]['nuclearResidual']<1e-7
    return elapsed,res

def compare(a,b):
    deltas=[abs(a[k]-b[k]) for k in ('energyHa','clampedEnergyHa')]
    deltas.append(max(abs(p['rmsA']-q['rmsA']) for p,q in zip(a['nuclei'],b['nuclei'])))
    deltas.append(max(abs(p['normalization']-1.) for p in b['nuclei']))
    assert all(np.isfinite(deltas))
    return deltas

def single(label,bas,iso,methods,repeats):
    atoms,sites=systems[label]
    times=[[] for _ in methods]
    peak=[np.zeros(4) for _ in methods]
    status=['reference']+['active']*(len(methods)-1)
    results=[None]*len(methods)
    # Warm up one invocation per engine. No retained geometry, density or reference state.
    for j,(fn,m) in enumerate(methods):
        _,results[j]=call(fn,atoms,sites,bas,iso,m)
    for it in range(repeats):
        order=list(range(len(methods)))
        if it%2:order.reverse()
        for j in order:
            if status[j] not in ('active','reference'):continue
            t,r=call(*[methods[j][0],atoms,sites,bas,iso,methods[j][1]])
            times[j].append(t)
            results[j]=r
        for j,s in enumerate(status):
            if s!='active':continue
            peak[j]=np.maximum(peak[j],compare(results[0],results[j]))
            if any(peak[j]>[2e-10,2e-10,1e-8,1e-10]):status[j]='accuracy'
            elif j==len(methods)-1 and statistics.median(times[j])>statistics.median(times[0]):status[j]='slower'
    med=list(map(statistics.median,times))
    row=dict(system=label,basis=bas,isotope=iso,atoms=atoms,sites=sites,timesMs=times,medianMs=med,
        speedup=[t/med[-1] for t in med[:-1]],maxAbsErrors=[v.tolist() for v in peak],
        status=status,energyHa=[r['energyHa'] for r in results],trace=results[-1]['trace'])
    print(label,bas,iso,[round(v,1) for v in med],row['speedup'],peak[-1],status[-1],flush=True)
    return row

def scan(old,basis,n,kind,memory=1024):
    if kind=='enol':
        frames=[enol(x) for x in np.linspace(-.24,.24,n)]
        sites=[6]
    else:
        frames=[[dict(water[0]),dict(water[1],y=float(x)),dict(water[2])] for x in np.linspace(.735,.775,n)]
        sites=[2,3]
    begin=time.perf_counter()
    refs=[[call(old,f,sites,basis,iso,'damped',memory=memory)[1] for iso in ('H','D')] for f in frames]
    elapsed=time.perf_counter()-begin
    rows=[]
    for workers,reuse in [(1,False),(1,True),(min(4,n),True)]:
        t=time.perf_counter()
        values=ae.neo_scan(frames,sites,basis=basis,workers=workers,reuse=reuse,memoryMB=memory)
        duration=time.perf_counter()-t
        diff=max(abs(r[1]['energyHa']-r[0]['energyHa']-new['neo']['deltaEnergyHa']) for r,new in zip(refs,values['points']))
        err=np.max([compare(r[i],new['neo'][iso]) for r,new in zip(refs,values['points']) for i,iso in enumerate(('H','D'))],axis=0)
        passed=diff<2e-10 and all(err<[2e-10,2e-10,1e-8,1.e-10])
        rows.append(dict(workers=workers,reuse=reuse,wallSeconds=duration,speedup=elapsed/duration,
                         passed=bool(passed),peak=err.tolist(),maxIsotopeErrorHa=diff,
                         shifts=[p['neo']['deltaEnergyHa'] for p in values['points']]))
        print('scan',kind,basis,workers,reuse,elapsed,duration,diff,passed,flush=True)
    return dict(basis=basis,frames=frames,sites=sites,memoryMB=memory,referenceSeconds=elapsed,comparisons=rows,
                referenceEnergiesHa=[[h['energyHa'],d['energyHa']] for h,d in refs])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--public',type=Path,required=True)
    p.add_argument('--previous',type=Path,help="Also time an intermediate development build")
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--repeats',type=int,default=3)
    p.add_argument('--scan',choices=['water','enol'])
    p.add_argument('--basis',default='6-31g')
    p.add_argument('--points',type=int,default=8)
    p.add_argument('--scan-memory-mb',type=int,default=1024,help='Per-process budget for both scan paths')
    opts=p.parse_args()
    def load(p):
        calc=runpy.run_path(str(p/'theory.py'))['calculate']
        return lambda s:calc(s,advanced=True)
    public=load(opts.public)
    methods=[(public,'damped')]
    labels=['public damped']
    if opts.previous and not opts.scan:
        methods.append((load(opts.previous),'projected'))
        labels.append('101 projected')
    methods.append((ae.quantum_study,'projected'))
    labels.append('102 projected')
    record=dict(host=platform.system(),machine=platform.machine(),python=platform.python_version(),pyscf=pyscf_version,
        engines=labels,version=ae.__version__,threads=1,rows=[])
    if opts.scan:
        record['scan']=scan(public,opts.basis,opts.points,opts.scan,opts.scan_memory_mb)
        opts.output.write_text(json.dumps(record,indent=2)+'\n')
        if not all(r['passed'] for r in record['scan']['comparisons']):
            raise SystemExit('Scan comparison failed')
    else:
        for name,basis,isotope in [('water','sto-3g','H'),('water','6-31g','H'),('water','cc-pvdz','H'),('water','cc-pvdz','D'),('LiH','6-31g','H'),('LiH','6-31g','D'),('HF','6-31g','H'),('dimer','cc-pvdz','H'),('enol','6-31g','H')]:
            record['rows'].append(single(name,basis,isotope,methods,opts.repeats))
            opts.output.write_text(json.dumps(record,indent=2)+'\n')
            if 'accuracy' in record['rows'][-1]['status']:
                raise SystemExit('Single-point comparison failed')
