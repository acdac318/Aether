"""Fast, offline verification. This never touches the saved electronic results."""
import sys, json, hashlib
from pathlib import Path
w=Path(__file__).resolve().parent
root=w.parents[1]
sys.path.insert(0,str(root/'bridge'))
import numpy as np
from scipy import constants
import observation_esipt as es
import quantum_observation as qo


def read(name):
    return json.loads((w/name).read_bytes())


for kind in ('hybrid','pbe'):
    data=read(kind+'-electronic.json')
    job=read(kind+'-run.json')
    d=job['model']
    ref=read(kind+'-result.json')
    digest=hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()
    assert digest==ref['sourceDigest']
    a0=constants.physical_constants['Bohr radius'][0]*1.e10
    e0=np.array([p['groundHa'] for p in data['points']])
    e1=np.array([p['excitedHa'] for p in data['points']])
    np.testing.assert_allclose(d['groundEV'],(e0-e0.min())*es.EH,atol=1.e-8)
    np.testing.assert_allclose(d['excitedEV'],(e1-e0.min())*es.EH,atol=1.e-8)
    grad=[p['gradientHaBohr'] for p in data['points'] if p['xA'] in d['bath']['xA']]
    bath=es.moving_bath(data['spectatorMassU'],data['xyzA'],np.array(data['hessianHaBohr2'])*es.EH/a0**2,
                       d['bath']['xA'],np.array(grad)*es.EH/a0,14,6)
    np.testing.assert_allclose(bath['omegaPerFs'],d['bath']['omegaPerFs'],rtol=1.e-7)
    # Mode signs and orientations within degenerate subspaces may differ.
    def gram(v):
        a=np.asarray(v['gradients'])/v['omegaPerFs']
        return a@a.T
    np.testing.assert_allclose(gram(bath),gram(d['bath']),rtol=1.e-7,atol=1.e-9)
    for l in es.MASS:
        assert ref[l]['transferQuantumYield'] is None
        tr=read(kind+'-traces.json')[l]['trace']
        pop=np.array(tr)[:,1]
        t=es.crossing(np.array(tr)[:,0], (pop-pop[0])/(1.-pop[0]), 1.-np.exp(-1.))
        assert abs(t-ref[l]['transfer63Fs'])<1.e-9
        print(kind,l,round(t,5),'fs',round(pop[-1],6),'at 150 fs')
job=json.loads((root/'examples/hbq-transfer.json').read_bytes())
result=qo.calculate(job)
receipt=read('mcp.json')['metrics']
for l in es.MASS:
    for key in ['transfer63Fs','enolDecayFs','finalPopulation']:
        assert abs(result[l][key]-receipt[l+'.'+key]) < 1.e-7
print('Electronic reconstruction, recorded crossing times and H/D 20 fs replay passed.')
