"""Γ-point numerical controls. Use --benchmark for complete 128-site ABBA runs."""
import gc
import json
import os
from pathlib import Path
import runpy
import sys
import time
import unittest

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key]='1'

import numpy as np

fixture=runpy.run_path(str(Path(__file__).with_name('periodic_dc_test.py')))
hydrogen=fixture['hydrogen']
neo=fixture['neo']
run=fixture['run']
states=('clamped','H','D')


def rocksalt():
    atoms=[]
    a=4.08
    for i,j,k in np.ndindex(2,2,2):
        atoms.append(dict(el='H' if (i+j+k)%2 else 'Li',x=i*a*.5,y=j*a*.5,z=k*a*.5))
    return dict(kind='periodicNEO',sites=[n+1 for n,x in enumerate(atoms) if x['el']=='H'],
                cores=1,memoryMB=2048,maxSeconds=280,toleranceHa=1e-8,
                bands=dict(cell=(np.eye(3)*a).tolist(),atoms=atoms,basis='gth-dzvp',mesh=[1]*3,precision=1e-4))


def compare(a,b):
    """Check all electronic eigenvalues, both isotope densities and energy differences."""
    for r in (a,b):
        assert r['converged'] and r['physicalConvergence']=='unresolved'
        for label in states:
            s=r[label]
            assert s['nuclearResidualHa']<1e-8
            assert s['trace'][-1]['residualHa']<10*r['settings']['toleranceHa']
            expected=sum({'Li':3,'H':1,'O':6}[atom['el']] for atom in r['settings']['bands']['atoms'])
            assert abs(s['electrons']-expected)<.002
            if label!='clamped':
                assert [v['atom'] for v in s['sites']]==r['settings']['sites']
    assert a['fftMesh']==b['fftMesh'] and a['mesh']==b['mesh']
    metrics=dict(energyHa=0.,gapEV=0.,bandsEV=0.,electronCount=0.,rmsA=0.,l1Change=0.,
                 deltaGapMeV=abs(a['deltaGapMeV']-b['deltaGapMeV']))
    for label in states:
        x,y=a[label],b[label]
        for key in ('energyHa','gapEV'):
            metrics[key]=max(metrics[key],abs(x[key]-y[key]))
        metrics['electronCount']=max(metrics['electronCount'],abs(x['electrons']-y['electrons']))
        for p,q in zip(x['points'],y['points'],strict=True):
            assert p['k']==q['k']
            metrics['bandsEV']=max(metrics['bandsEV'],float(np.max(abs(np.subtract(p['energiesEV'],q['energiesEV'])))))
        if label!='clamped':
            metrics['l1Change']=max(metrics['l1Change'],abs(x['densityChangeL1']-y['densityChangeL1']))
            for h,j in zip(x['sites'],y['sites'],strict=True):
                metrics['rmsA']=max(metrics['rmsA'],abs(h['rmsA']-j['rmsA']))
    limits=dict(energyHa=1e-8,gapEV=1e-7,bandsEV=1e-7,electronCount=1e-8,
                rmsA=1e-8,l1Change=1e-8,deltaGapMeV=1e-5)
    for key in metrics:
        if not metrics[key]<limits[key]:raise AssertionError((key,metrics[key]))
    return metrics


class Gamma(unittest.TestCase):
    def test_partial_planes(self):
        # MPI boundaries generally split both rows and planes.
        class Cell:
            nbas=2
            def lattice_vectors(self):return np.eye(3)*6
            def atom_coords(self):return np.array([[0.,0.,0.],[1.,2.,3.]])
            def nao_nr(self):return 2
            def bas_angular(self,i):return 0
            def bas_atom(self,i):return i
            def bas_exp(self,i):return np.array([.5,.4])
            def bas_ctr_coeff(self,i):return np.array([[.7],[.3]])
        evaluate=neo['_separable_gamma']
        cell=Cell()
        grid=(7,5,3)
        full=evaluate(cell,grid,lambda:None)
        for ranks in (2,4,8,105):
            pieces=[evaluate(cell,grid,lambda:None,slice(i*105//ranks,(i+1)*105//ranks))
                    for i in range(ranks)]
            np.testing.assert_array_equal(np.concatenate(pieces),full)

    def test_operator(self):
        rng=np.random.default_rng(42)
        a=rng.standard_normal((501,50))/np.sqrt(501)
        a[:,-1]=.9*a[:,0]+.1*a[:,-1]
        gram=a.T@a
        # Both one-sign cases, both offsets, and a sparse field with large outliers.
        v=rng.uniform(-1,1,len(a))
        sp=np.zeros(len(a))
        sp[0],sp[-1]=-30.,45.
        for field in (v+1,v-1,v-.1,v+.1,sp,v*0):
            ref=a.T@(a*field[:,None])
            actual=neo['_gamma_weight'](a,field,gram)
            np.testing.assert_allclose(actual,ref,rtol=1e-13,atol=3e-15)
        occ=rng.standard_normal((50,17))
        np.testing.assert_allclose(neo['_gamma_density'](a,occ),2*np.sum((a@occ)**2,axis=1),rtol=2e-15)

    def test_filling(self):
        p=np.diag([2.,2.,0.,0.])
        for diag,expected in [([-2,-1,1,2],True),([-2,1,-1,2],False),([-2,0,0,2],False)]:
            self.assertEqual(neo['_same_filling'](np.diag(diag),p,2),expected)
        with self.assertRaises(ValueError):
            neo['validate'](dict(hydrogen([1]*3),gammaKernel='unvalidated'))

    def test_variable_density(self):
        # No mirror plane. The undamped shortcut must stay disabled.
        q=dict(hydrogen([4,2,2],True),aoMode='separable',experimentalFFT=True,
               fftMesh=[69,35,35],electronicSolver='full')
        q['bands']['atoms'][3]['z']+=.11
        q['bands']['atoms'][3]['x']-=.03
        a=run(dict(q,gammaKernel='reference'))
        b=run(q)
        self.assertEqual(b['acceleration']['gammaKernel'],'blocked-syrk')
        self.assertEqual(b['acceleration']['stationaryUpdates'],0)
        self.assertGreater(b['H']['densityChangeL1'],1e-5)
        print('Variable density',compare(a,b),flush=True)


def summarize(series):
    ref=series[0]['result']
    times={'auto':[],'reference':[]}
    peaks={}
    for item in series:
        mode=item['spec']['gammaKernel']
        r=item['result']
        assert r['acceleration']['gammaKernel']==('reference' if mode=='reference' else 'blocked-syrk')
        assert len(r['H']['sites'])==len(item['spec']['sites'])==len(r['D']['sites'])
        assert 'translationReduction' not in r
        assert {k:v for k,v in item['spec'].items() if k!='gammaKernel'}=={
               k:v for k,v in series[0]['spec'].items() if k!='gammaKernel'}
        times[mode].append(item['seconds'])
        for key,value in compare(ref,r).items():peaks[key]=max(peaks.get(key,0.),value)
        print(mode,item['seconds'],[len(r[k]['trace']) for k in states],r['deltaGapMeV'])
    print(json.dumps(dict(times=times,worstDifferences=peaks,
                         speedup=float(np.mean(times['reference'])/np.mean(times['auto']))),indent=2))


def benchmark(variant):
    from pyscf.pbc import gto,dft
    modes=('reference','auto','auto','reference')
    if variant=='lih':
        job=rocksalt()
        modes=modes[:2]
    elif variant=='cube':
        job=dict(hydrogen([4,4,4]),aoMode='separable',experimentalFFT=True,
                 fftMesh=[69]*3,electronicSolver='full')
    else:
        job=dict(hydrogen([8,8,1],True),aoMode='separable',experimentalFFT=True,
                 fftMesh=[137,137,19],electronicSolver='full')
    run(hydrogen([1,1,1]))
    series=[]
    for mode in modes:
        gc.collect()
        spec=dict(job,gammaKernel=mode)
        t=time.perf_counter()
        r=run(spec)
        series.append(dict(seconds=time.perf_counter()-t,spec=spec,result=r))
    summarize(series)


if __name__=='__main__':
    if sys.argv[1:]==['--benchmark']:benchmark('layer')
    elif sys.argv[1:]==['--benchmark-cube']:benchmark('cube')
    elif sys.argv[1:]==['--benchmark-lih']:benchmark('lih')
    else:unittest.main()
