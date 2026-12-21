"""Run dynamics and numerical controls before comparing to any experiment."""
from pathlib import Path
import os, time, json, sys, copy, platform, hashlib, random, statistics, runpy
import numpy as np, scipy
w=Path(__file__).resolve().parent
root=w.parents[1]
sys.path.insert(0,str(root/'bridge'))
import observation_esipt as es
import quantum_observation


def dump(name,v):
    (w/name).write_text(json.dumps(v,allow_nan=False,indent=1)+'\n')


def diagnostic(r):
    a=np.asarray(r['trace'])
    return {**{k:v for k,v in r.items() if k not in ('columns','trace')},
            'relativeEnolSignal150':float(a[-1,2]/a[0,2]) if np.isclose(a[-1,0],150) else None,
            'lastFifthMean':float(np.mean(a[4*len(a)//5:,1])),
            'lastFifthRange':float(np.ptp(a[4*len(a)//5:,1])),
            'drag10PerFs':float(np.interp(10,a[:,0],a[:,7]))}


def dynamical_run(key, job):
    q=job['settings']
    print('start',key,q,flush=True)
    t=time.perf_counter()
    r=quantum_observation.calculate(job)
    print('finished',key,round(time.perf_counter()-t,2),flush=True)
    out=dict(settings=q,sourceDigest=hashlib.sha256(json.dumps(job['model'],sort_keys=True).encode()).hexdigest(),
             wallSeconds=r['wallSeconds'],transferTimeRatioDoverH=r['transferTimeRatioDoverH'])
    for label in es.MASS:
        out[label]=diagnostic(r[label])
        print(key,label,' '.join(k+'='+str(round(r[label][k],8) if r[label][k] is not None else None) for k in ['transfer63Fs','enolDecayFs','finalPopulation','maxEdgeProbability','normDrift','energyDriftEV','maxPopulationSE']),flush=True)
    dump(key+'-result.json',out)
    dump(key+'-traces.json',{k:dict(columns=r[k]['columns'],trace=r[k]['trace']) for k in es.MASS})
    return out


def main(name, job):
    q=dict(grid=255,dtFs=.02,steps=7500,stride=10,replicas=256,temperatureK=298.15,seed=20261222)
    job['settings']=q
    dump(name+'-run.json',job)
    return dynamical_run(name,job)


def controls(name, job):
    q=dict(grid=255,dtFs=.02,steps=7500,stride=10,replicas=32,temperatureK=298.15,seed=20261222)
    data=job['model']
    coarse=copy.deepcopy(data)
    for table,keys in [(coarse,['xA','groundEV','excitedEV','oscillatorStrength']),
                       (coarse['bath'], ['xA','gradients'])]:
        if len(table['xA'])%2==0:
            raise ValueError('Need both endpoints')
        for key in keys:
            table[key]=table[key][::2]
    alternate=copy.deepcopy(data)
    alternate['bath']['gradients']=np.zeros_like(alternate['bath']['gradients']).tolist()
    cases=[('nominal',q,data),('dt',dict(q,dtFs=.01,steps=15000,stride=20),data),
           ('grid',dict(q,grid=511),data),('electronic',q,coarse),
           ('closed',dict(q,temperatureK=0,replicas=0),alternate),
           ('stationary',dict(q,temperatureK=0,replicas=0),data)]
    out={}
    for tag,settings,model in cases:
        row=dynamical_run(name+'-'+tag,dict(job,settings=settings,model=model))
        out[tag]=row
        if tag=='nominal':
            tr=json.loads((w/(name+'-nominal-traces.json')).read_text())
        else:
            actual=json.loads((w/(name+'-'+tag+'-traces.json')).read_text())
            for k in es.MASS:
                a=np.array(actual[k]['trace'])
                r=np.array(tr[k]['trace'])
                row[k]['populationMaxAbsDelta']=float(abs(a[:,1]-r[:,1]).max())
                row[k]['populationEarlyMaxAbsDelta']=float(abs(a[:101,1]-r[:101,1]).max())
    dump(name+'-controls.json',out)


def timing(job, rounds):
    pulsejob=json.loads((w/'pulse-input.json').read_bytes())['input']
    q=pulsejob['settings']
    pulse=runpy.run_path(str(root/'bridge'/'isotope_pulse.py'))
    light=dict(pulses=[dict(q['pulse'],axis=[0,0,1])])
    model,info=pulse['model'](q,pulsejob['table'],'H',q['grid'],q['levels'])
    before=runpy.run_path(str(w/'prior'/'observation_open.py'))['evolve']
    after=runpy.run_path(str(root/'bridge'/'observation_open.py'))['evolve']
    def oldtest(use_old):
        r=(before if use_old else after)(model,light)
        return np.array([x['populations']+list(x['jumpCounts'].values()) for x in r['trace']])
    settings=dict(grid=127,dtFs=.04,steps=500,stride=5,replicas=16,temperatureK=298.15,seed=20261222)
    def newtest(use_old):
        return np.array([es.propagate(job['model'],label,settings,reference=use_old)['trace'] for label in es.MASS])
    out=dict(host=platform.machine(),python=sys.version.split()[0],scipy=scipy.__version__,numpy=np.__version__,
             threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']},
             pulseSettings=q,transferSettings=settings,seed=103)
    rand=random.Random(103)
    for name,f in [('vibrationalPulse',oldtest),('esipt',newtest)]:
        baseline=f(True)
        f(False)
        raw=[]
        for i in range(rounds):
            order=[True,False]
            rand.shuffle(order)
            for old in order:
                t=time.perf_counter()
                check=f(old)
                sec=time.perf_counter()-t
                delta=float(np.max(abs(check-baseline)))
                assert delta<1.e-10
                raw.append(dict(block=i,reference=old,seconds=sec,delta=delta))
        old,new=[statistics.median(v['seconds'] for v in raw if v['reference']==k) for k in [True,False]]
        out[name]=dict(raw=raw,reference=old,fast=new,speedup=old/new,maxDelta=max(s['delta'] for s in raw))
        print(name,old,new,old/new,out[name]['maxDelta'],flush=True)
    dump('timing-'+sys.argv[1]+'.json',out)


if __name__=='__main__':
    name=sys.argv[1]
    job=json.loads((w/(name+'-input.json')).read_bytes())
    if sys.argv[2]=='main': main(name,job)
    elif sys.argv[2]=='controls': controls(name,job)
    elif sys.argv[2]=='timing': timing(job,int(sys.argv[3]))
