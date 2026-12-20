"""Local validation gallery. Run with Python -I -B, PySCF/NumPy/SciPy and Node.
The comparison values never enter the solvers. No external jobs or downloads.
"""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
import hashlib, json, math, sys, platform, subprocess, tempfile, time
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import scipy
from scipy import constants as const
import pyscf
from pyscf import lib, fci
lib.num_threads(1)
ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/'docs' if (ROOT/'docs/water-replay.json').is_file() else ROOT.parent/'docs'
sys.path[:0]=[str(ROOT/'bridge'),str(ROOT/'tools')]
import periodic_neo, water_variational, lih_reference, hubbard_ring, instanton
import isotope_pcet, observation_open, nonadiabatic, theory
WATER=json.loads((DOCS/'water-replay.json').read_bytes())
CLOCK=time.perf_counter

def timed(f,*args,**kwargs):
    start=CLOCK()
    ans=f(*args,**kwargs)
    return ans, CLOCK()-start

def crystals():
    template=json.loads((ROOT/'examples/periodic-neo.json').read_bytes())
    raw=[]
    for n in [1,2,3,4]:
        j=dict(template,cores=1,bands=dict(template['bands'],mesh=[n]*3))
        r,seconds=timed(periodic_neo.calculate,j)
        assert r['converged']
        raw.append(dict(input=j,elapsed=seconds,converged=r['converged'],
                        physical=r['physicalConvergence'],shiftMeV=r['deltaGapMeV'],
                        branches={s:{k:r[s][k] for k in ('gapEV','energyHa','vbmK','cbmK')} for s in ('clamped','H','D')}))
    return raw

def molecules():
    atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=0,y=.757,z=.586),
           dict(el='H',x=0,y=-.757,z=.586)]
    out=[]
    for basis in ('6-31g','cc-pvdz','cc-pvtz','def2-tzvp'):
        for iso in 'HD':
            j=dict(kind='NEO-HF',atoms=atoms,nuclei=[dict(atom=i,isotope=iso) for i in (2,3)],
                   basis=basis,cores=1,memoryMB=3072,maxCycle=150,nuclearMixer='projected')
            r,seconds=timed(theory.calculate,j,advanced=True)
            assert r['converged']
            ref=next(x for x in WATER['external'][0] if x['basis']==basis and x['isotope']==iso)
            cov=np.array([n['covarianceA2'] for n in r['nuclei']])
            mu=np.array([n['offsetA'] for n in r['nuclei']])
            out.append(dict(input=j,energyHa=r['energyHa'],referenceHa=ref['energyHa'],offsetA=mu.tolist(),
                            covarianceA2=cov.tolist(),elapsed=seconds,converged=r['converged'],steps=len(r['trace']),
                            absErrorHa=abs(r['energyHa']-ref['energyHa']),
                            maxCenterErrorA=float(np.max(abs(mu-ref['offsetsA']))),
                            maxCovErrorA2=float(np.max(abs(cov-ref['covA2'])))))
    return out

def spectra():
    data=[]
    with tempfile.TemporaryDirectory() as t:
        folder=Path(t)
        for i,x in enumerate(WATER['points']):
            (folder/f'{i:03}.json').write_text(json.dumps(x))
        for n,m in [(21,27),(25,32)]:
            (fun,fit),seconds=timed(water_variational.fit,folder,8,'limit')
            out=dict(fit=fit,fitSeconds=seconds)
            for iso in 'HD':
                ans,dt=timed(water_variational.solve,fun,iso,n,m)
                out[iso]=dict(ans,elapsed=dt)
            data.append(out)
    return data

def strong():
    h=-np.roll(np.eye(6),1,0)
    h=h+h.T
    eri=np.zeros((6,)*4)
    idx=np.arange(6)
    data=[]
    for u in (2.,4.,8.,24.):
        eri[idx,idx,idx,idx]=u
        j=dict(kind='hubbardRing',sites=6,uOverT=[u])
        r,seconds=timed(hubbard_ring.calculate,j)
        def reference():
            e,ci=fci.direct_spin1.kernel(h,eri,6,(3,3),tol=1e-12)
            dm=fci.direct_spin1.make_rdm12(ci,6,(3,3))[1]
            return dict(energyOverT=e,doubleOccupancy=dm[idx,idx,idx,idx].sum()/12)
        ref,rt=timed(reference)
        data.append(dict(input=j,elapsed=seconds,referenceSeconds=rt,values=r['rows'][0],reference=ref))
    return data

def tunnelling():
    j=dict(kind='instanton',durationFs=120,beadCounts=[129,257,513],
           coordinates=[dict(label='q',massU=1.007825,startA=-.4,endA=.4,barrierEV=.18,deuterate=True),
                        dict(label='R',massU=12,startA=0,endA=0,forceEVPerA2=8)])
    r,s=timed(instanton.calculate,j)
    out=dict(input=j,elapsed=s,converged=r['converged'])
    for iso,mass in [('H',1.007825),('D',2.014102)]:
        ref=4/3*.4e-10*math.sqrt(2*mass*const.atomic_mass*.18*const.e)/const.hbar
        out[iso]=dict(action=r[iso]['actionOverHbar'],analytic=ref,refinement=r[iso]['refinements'])
    return out

def transfer():
    j=dict(couplingEV=.001,lambdaEV=.5,deltaGEV=-.1,donorCm=3000,acceptorCm=2800,
           displacementA=.4,temperature=298.15,levels=24)
    rev=dict(j,donorCm=2800,acceptorCm=3000,deltaGEV=.1)
    a,s=timed(isotope_pcet.pcet_rate,j)
    b,t=timed(isotope_pcet.pcet_rate,rev)
    kt=const.k*j['temperature']/const.e
    out=dict(input=[j,rev],elapsed=s+t,kie=a['kie'],converged=a['converged'] and b['converged'])
    for iso in 'HD':
        x=a[iso]
        ref=math.exp(-x['deltaG00EV']/kt)*math.expm1(-2*x['donorZpeEV']/kt)/math.expm1(-2*x['acceptorZpeEV']/kt)
        out[iso]=dict(k=x['ratePerSecond'],reverse=b[iso]['ratePerSecond'],detailedBalance=ref)
    return out

def relaxation():
    j=dict(hamiltonian=[[0.,0.],[0.,0.]],initial=dict(state=1),duration=10.,dt=.1,stride=9,
           jumps=[dict(name='return',rate=.035,**{'from':1,'to':0}),dict(name='quench',perMolar=.1,species='Q',**{'from':1,'to':0})])
    sample=dict(concentrationsM={'Q':.3})
    r,s=timed(observation_open.evolve,j,None,sample)
    return dict(input=[j,sample],elapsed=s,trace=[dict(t=x['time'],value=x['populations'][1],
                analytic=math.exp(-.065*x['time'])) for x in r['trace']])

def crossing():
    j=nonadiabatic.example()
    r,s=timed(nonadiabatic.run,j)
    return dict(input='bridge/nonadiabatic.py example()',elapsed=s,diagnostics=r['diagnostics'],
                refinement=r['refinement'],warnings=r['warnings'],final=r['samples'][-1])

def digest(p):
    return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
if __name__=='__main__':
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=True,parents=True)
    tasks={'molecular':molecules,'solid':crystals,'vibrations':spectra,'li':lih_reference.compare,
           'hubbard':strong,'instanton':tunnelling,'pcet':transfer,'decay':relaxation,'crossing':crossing}
    env=dict(threads=1,platform=platform.system(),cpu=platform.processor(),arch=platform.machine(),
             python=platform.python_version(),pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__)
    failures=[]
    for name in sys.argv[2:] or list(tasks):
        print(name,flush=True)
        try:
            value,seconds=timed(tasks[name])
            record=dict(task=name,environment=env,utc=datetime.now(timezone.utc).isoformat(),elapsed=seconds,result=value)
            body=json.dumps(record,allow_nan=False,default=lambda x:x.item())
            with (dest/(name+'.json')).open('x',encoding='utf-8') as f:f.write(body+'\n')
            print('  %.3fs'%seconds,flush=True)
        except Exception as e:
            import traceback
            traceback.print_exc()
            failures.append(name)
    if failures:raise SystemExit('Failed: '+','.join(failures))
