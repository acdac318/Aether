"""Opt-in local validation runs for periodic_probes (no external data required)."""
import sys
import numpy as np
from pathlib import Path
import runpy

root = Path(__file__).resolve().parents[1]
p = runpy.run_path(str(root/'bridge/periodic_probes.py'))


def metal():
    q = runpy.run_path(str(root/'tests/periodic_metal_test.py'))['primitive']()
    q['bands'].update(precision=1.e-4,mesh=[1]*3)
    q.update(fftMesh=[41]*3,toleranceHa=1.e-9)
    q['bands']['atoms'][1]['x'] += .04
    r = p['_local']('periodic_neo')['calculate'](q)
    print('9-electron energy, point density',r['H']['energyHa'],
          p['nuclear_profile'](r,'H',2,[1,0,0],[-.3,.3])['extrema'],flush=True)
    dos = p['metallic_dos'](r,'H',np.linspace(-20,20,101),.2)
    assert abs(dos['integratedAllElectrons']-9.) < 1.e-8
    dx = np.zeros((4,3))
    dx[1,0] = 1.
    z = p['derivatives'](q,displacements=[dx,np.tile([1,0,0],(4,1))],strains=[np.eye(3)/3])
    print(z['elapsedSeconds'],z['force'],z['stress'],flush=True)
    assert z['complete'] and z['geometrySolves']==13
    assert max(abs(v) for v in z['force'][1]['fine'].values()) < 1.e-6
    assert max(z['force'][0]['spread'].values()) < 1.e-4
    assert max(z['stress'][0]['spread'].values()) < .01


def krks(els, lattice, frac, **inputs):
    atoms = [dict(el=k,x=x,y=y,z=z) for k,(x,y,z) in zip(els,(np.asarray(frac)@lattice).tolist())]
    q = dict(atoms=atoms,cell=lattice.tolist(),mesh=[1]*3,precision=1.e-4,cores=1,
             memoryMB=1024,maxSeconds=120,maxCycles=40)
    q.update(inputs)
    r = p['ks_probe'](q,export=True,tolerance_Ha=1.e-11 if 'smearingHa' not in q else 1.e-10)
    print(els,r['stage'],r['elapsedSeconds'],r.get('reason'),r.get('electronCount'),r.get('energyHa'),
          r.get('freeEnergyHa'),r.get('occupations'),r.get('eigenResidualEV'),r['fftMesh'],r['trace'][-1:],flush=True)
    if not r['converged']:
        assert 'energyHa' not in r and 'fockHa' not in r
    return r


def al():
    q = dict(basis='gth-szv',pseudo='gth-pade',xc='lda,vwn',smearingHa=.02)
    x = krks(['Al'],2.025*(1-np.eye(3)),[[0,0,0]],**q)
    y = krks(['Al','Li'],3.2*np.eye(3),[[0,0,0],[.5,.5,.5]],**q)
    for row,count in [(x,3),(y,6)]:
        assert row['converged'] and abs(row['occupations'].sum()-count)<1.e-8


def fold():
    q = dict(basis='gth-szv',pseudo='gth-pade',xc='lda,vwn',smearingHa=.02)
    lattice = 2.025*(1-np.eye(3))
    a = krks(['Al'],lattice,[[0,0,0]],mesh=[2,1,1],**q)
    b = krks(['Al','Al'],np.diag([2,1,1])@lattice,[[0,0,0],[.5,0,0]],**q)
    if a['converged'] and b['converged']:
        print('Free energy difference (meV/formula)',(a['freeEnergyHa']-.5*b['freeEnergyHa'])*1000*p['HA_EV'])


def sulfide_fold():
    q = runpy.run_path(str(root/'tests/periodic_metal_test.py'))['primitive']()
    q['bands'].update(precision=1.e-4,mesh=[2,1,1])
    q.update(toleranceHa=1.e-9,fftMesh=[41]*3)
    solver = p['_local']('periodic_neo')['calculate']
    a = solver(q)
    print('primitive',a['elapsedSeconds'],a['electronCount'],a['kWeights'],flush=True)
    lattice = np.asarray(q['bands']['cell'])
    q.update(fftMesh=[83,41,41],sites=[2,3,4,6,7,8])
    q['bands'].update(mesh=[1]*3,cell=(np.diag([2,1,1])@lattice).tolist())
    q['bands']['atoms'] += [dict(el=i['el'],**{k:i[k]+float(v) for k,v in zip('xyz',lattice[0])})
                            for i in q['bands']['atoms']]
    b = solver(q)
    print('doubled',b['elapsedSeconds'],b['electronCount'],b['kWeights'],flush=True)
    np.testing.assert_allclose(a['kWeights'], [.5,.5], rtol=0, atol=1.e-12)
    np.testing.assert_allclose(b['kWeights'], [1.], rtol=0, atol=1.e-12)
    for label in ('clamped','H','D'):
        diff = (a[label]['freeEnergyHa']-.5*b[label]['freeEnergyHa'])*1000*p['HA_EV']
        print(label, 'free energy difference meV/formula',diff,
              'electrons',a[label]['electrons'],b[label]['electrons'],flush=True)
        np.testing.assert_allclose([a[label]['electrons'],b[label]['electrons']], [9.,18.],
                                   rtol=0, atol=1.e-8)
        # Even vs odd sampling lengths preclude exact cancellation of FFT errors.
        assert abs(diff)<.01, (label,diff)


def halide():
    krks(['Pb','Cs','Cl','Cl','Cl'],5.8*np.eye(3),
         [[0,0,0],[.5,.5,.5],[.5,0,0],[0,.5,0],[0,0,.5]],
         basis='gth-szv-molopt-sr',pseudo='gth-pbe',xc='pbe',maxSeconds=110,maxCycles=35)


if __name__=='__main__':
    for name in sys.argv[1:]:
        {'metal':metal,'al':al,'fold':fold,'halide':halide,'sulfide':sulfide_fold}[name]()
