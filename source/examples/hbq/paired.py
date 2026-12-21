"""Paired Monte Carlo precision on a fixed Hamiltonian, conditional on the bath model."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from validate import es, np, json, dump, w
name=sys.argv[1]
job=json.loads((w/(name+'-run.json')).read_text())
q=job['settings']
x=np.arange(0,q['steps']+1,q['stride'])*q['dtFs']
traces={}
for label in es.MASS:
    m=es.prepare(job['model'],es.MASS[label],q['grid'])
    init=es.sample(m['w'],q['replicas'],q['temperatureK'],q['seed'])
    tr=[]
    for i in range(0,q['replicas'],32):
        z,norm,de=es.evolve(m,tuple(a[i:i+32] for a in init),q['dtFs'],q['steps'],q['stride'])
        assert norm<1e-9 and de<1e-4
        tr.append(z[:,:,[0,1,2,4]])
    a=np.concatenate(tr,axis=1)
    expected=np.asarray(json.loads((w/(name+'-traces.json')).read_text())[label]['trace'])
    delta=float(abs(a.mean(axis=1)-expected[:,[1,2,3,5]]).max())
    print('replica alignment',label,delta,flush=True)
    assert delta<1e-9
    traces[label]=a
np.savez_compressed(w/(name+'-paired.npz'),timeFs=x,**traces)
rng=np.random.default_rng(219)
n=q['replicas']
weights=rng.multinomial(n,np.full(n,1./n),size=2000)/n
def ci(values):
    check=values[np.isfinite(values)]
    if not len(check):return None
    return dict(quantiles025_50_975=np.quantile(check,[.025,.5,.975]).tolist(),
                se=float(np.std(check,ddof=1)),finite=len(check))
stats={}
raw={}
for label,a in traces.items():
    pp=weights@a[:,:,0].T
    ee=weights@a[:,:,1].T
    t=np.array([es.crossing(x,(y-y[0])/(1-y[0]),1-1/np.e) for y in pp],dtype=float)
    decay=np.array([es.crossing(x,1-y/y[0],1-1/np.e) for y in ee],dtype=float)
    raw[label]=dict(transfer63Fs=t,enolDecayFs=decay,finalPopulation=pp[:,-1],relativeEnolSignal150=ee[:,-1]/ee[:,0])
    stats[label]={key:ci(v) for key,v in raw[label].items()}
    stats[label]['largestSingleEdgeProbability']=float(a[:,:,3].max())
stats['DminusH']={key:ci(raw['D'][key]-raw['H'][key]) for key in raw['H']}
stats['timeRatioDoverH']=ci(raw['D']['transfer63Fs']/raw['H']['transfer63Fs'])
stats['note']='Two-sided paired percentile bootstrap of the Wigner initial samples only, 2000 resamples, seed 219. No model or measurement uncertainty.'
dump(name+'-bootstrap.json',stats)
print(stats['DminusH']['finalPopulation'],stats['timeRatioDoverH'])
