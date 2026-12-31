import json
import importlib.util
import time
from pathlib import Path
import runpy
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
P = runpy.run_path(str(ROOT / 'bridge/atom_pimd.py'))
calculate = P['calculate']


def example():
    return json.loads((ROOT/'examples/atom-pimd.json').read_text(encoding='utf-8'))


def traps(**override):
    job=dict(kind='atomPimd',atoms=[dict(el='H',massU=m,x=idx,y=0,z=0)
                                   for idx,m in enumerate([1.007825,2.014102])],
             potential=dict(type='harmonic',springEVPerA2=6.),temperatureK=300,beads=16,replicas=12,
             burnIn=600,steps=4000,dtFs=.25,frictionFs=6,stride=4,seed=218)
    return {**job,**override}


class AtomPathTests(unittest.TestCase):
    def test_probe_variance_resolves_small_fluctuations(self):
        import statistics
        from unittest.mock import patch
        job=traps(atoms=[dict(el='Ar',massU=39.948,x=i*1.e4,y=0,z=0) for i in range(2)],
                  beads=3,replicas=2,temperatureK=1,steps=10,burnIn=0,stride=1,
                  dtFs=.0001,probe=[0,1])
        monitor=P['SiteMonitor']
        contacts=monitor.contacts
        for burn,stride in ((0,1),(3,4)):
            samples=[]
            def capture(self,step,x):
                prod=step-burn-1
                if prod>=0 and prod%stride==0:
                    samples.extend(np.linalg.norm(x[:,:,0]-x[:,:,1],axis=-1).ravel().tolist())
                return contacts(self,step,x)
            with patch.object(monitor,'contacts',capture):
                s=calculate(dict(job,burnIn=burn,stride=stride))['statistics']
            self.assertEqual(len(samples),6*s['framesPerReplica'])
            self.assertGreater(s['pairStdA'],0.)
            np.testing.assert_allclose(s['pairStdA'],statistics.pstdev(samples),rtol=1.e-12,atol=0.)
            self.assertEqual(s['pairMeanA'],statistics.mean(samples))

    def test_contact_records_and_fallback(self):
        rng=np.random.default_rng(162)
        for n in (48,64,72,128,192):
            for box in (None,np.array([n*2.,9.,10.])):
                options=dict(beads=3,replicas=2)
                candidate=P['SiteMonitor'](options,n,box)
                reference=P['SiteMonitor'](options,n,box)
                reference._update_contact_records=lambda step,x:False
                x=np.zeros((6,n,3))
                x[:,:,0]=np.arange(n)*2.
                success=[]
                method=candidate._update_contact_records
                def capture(step,z):
                    ok=method(step,z)
                    success.append(ok)
                    return ok
                candidate._update_contact_records=capture
                for step in range(9):
                    z=x+rng.normal(size=x.shape)*.035
                    if step==3:
                        z[0,1:4,0]=[2.,3.,4.]
                        z[0,1:4,1:]=0.
                    if step==8:
                        # A nonlocal atom crosses the envelope and sets a record.
                        z[4,-1]=z[4,3]+[.25,0.,0.]
                    for monitor in (candidate,reference):monitor.contacts(step,z)
                    np.testing.assert_array_equal(candidate.distance,reference.distance)
                    np.testing.assert_array_equal(candidate.r_event,reference.r_event)
                self.assertTrue(success[0])
                self.assertFalse(success[2])
                self.assertFalse(success[-1])
                guard=P['SiteMonitor'](dict(options,safety=dict(minContactA=1.65)),n,box)
                guard.contacts(0,x)
                guard.contacts(1,x)
                x[2,2,0]-=.5
                with self.assertRaisesRegex(ValueError,'Contact below minContactA'):
                    guard.contacts(2,x)

    def test_isotope_reference(self):
        out=calculate(traps())
        a,s=out['accuracy'],out['statistics']
        self.assertAlmostEqual(a['exactEnergyEV'],.4096076218,places=8)
        self.assertLess(abs(a['samplingErrorEV']),4*s['energySEEV'])
        self.assertLess(a['finiteBeadEnergyEV'],a['exactEnergyEV'])
        self.assertLess(out['atoms'][1]['gyrationA'],out['atoms'][0]['gyrationA'])
        self.assertAlmostEqual(s['energyEV'],s['kineticEV']+s['potentialEV'])
        self.assertEqual(len(out['chart']['series']),3)
        self.assertEqual(out['physicalConvergence'],'unresolved')
        json.dumps(out,allow_nan=False)

    def test_classical_and_repeatability(self):
        j=traps(beads=1,replicas=1,steps=50,burnIn=20)
        a,b=calculate(j),calculate(j)
        self.assertEqual(a['statistics'],b['statistics'])
        self.assertAlmostEqual(a['accuracy']['finiteBeadEnergyEV'],6*P['KB']*300)
        self.assertAlmostEqual(a['statistics']['kineticEV'],3*P['KB']*300)
        self.assertIsNone(a['statistics']['energySEEV'])
        self.assertAlmostEqual(a['statistics']['rmsGyrationA'],0.)

    def test_periodic_example(self):
        out=calculate(example())
        self.assertEqual(out['boxA'],[10.8]*3)
        self.assertEqual(len(out['atoms']),32)
        s=out['statistics']
        self.assertEqual(s['configurationsEvaluated'],8976)
        self.assertEqual(s['contactListReuses'],561)
        self.assertTrue(1<s['neighborRebuilds']<560)
        self.assertTrue(3.5<s['pairMeanA']<4.2)
        self.assertGreater(s['pairStdA'],0)
        self.assertAlmostEqual(out['table']['rows'][-1][-1],s['energyEV']*1000/32)
        self.assertLess(s['maxBufferedPairs'],16*32*31//2)
        json.dumps(out,allow_nan=False)

    def test_exact_contact_reuse_and_sparse_fallback(self):
        j,x,box,_,_=P['inputs'](example())
        rng=np.random.default_rng(38)
        for sparse in (False,True):
            cell=None if sparse else box
            pair=P['PairForces'](j['potential'],cell,64*2**20)
            direct=P['SiteMonitor'](j,len(x),cell)
            cached=P['SiteMonitor'](j,len(x),cell)
            for step in range(3):
                q=x+rng.normal(0,.05,(j['beads']*j['replicas'],*x.shape))
                if sparse:q[:,-1,0]+=100
                direct.contacts(step,q)
                e,f=pair(q,monitor=cached,step=step)
                np.testing.assert_allclose(direct.distance,cached.distance,rtol=0,atol=5.e-15)
                np.testing.assert_array_equal(direct.r_event,cached.r_event)
            self.assertEqual(cached.shared,0 if sparse else 3)

    def test_electronic_input_validation(self):
        j=json.loads((ROOT/'examples/pimd-water.json').read_text())
        for extra in [dict(type='ase'),dict(method='MP2'),dict(basis='../test'),dict(reuseDensity=1),
                      dict(charge=True),dict(auditEvery=-1),dict(gridLevel=6),dict(path='pyscf')]:
            with self.assertRaises(ValueError):
                P['inputs']({**j,'potential':{**j['potential'],**extra}})
        with self.assertRaises(ValueError):
            P['inputs']({**j,'boxA':[10,10,10]})

    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'Optional PySCF is not installed')
    def test_pbe_water_gradient_and_cold_check(self):
        from pyscf import lib
        job=json.loads((ROOT/'examples/pimd-water.json').read_text())
        a=calculate(job)
        s=a['statistics']['electronic']
        self.assertEqual((s['duplicateGeometries'],s['coldChecks'],s['geometryEvaluations']),(1,2,9))
        self.assertLess(s['maxAuditForceEVPerA'],1.e-4)
        self.assertEqual(a['physicalConvergence'],'unresolved')
        # Independent central difference along one Cartesian O-H component.
        for method in ('RHF','PBE','PBE0','B3LYP'):
            spec=dict(job['potential'],method=method,reuseDensity=False)
            if method=='RHF':spec.pop('gridLevel')
            j,x,_,names,_=P['inputs'](dict(job,potential=spec,beads=4))
            with self.subTest(method=method),lib.with_omp_threads(1):
                evaluate=P['ElectronicForces'](j,names,x,time.perf_counter()+60)
                delta=np.zeros_like(x)
                delta[1,0]=1.e-4
                (_,low,high),f=evaluate(np.array([x,x-delta,x+delta]))
                self.assertAlmostEqual((low-high)/2.e-4,f[0,1,0],delta=1.e-5)
        failed={**job,'potential':dict(type='pyscf',method='RHF',basis='6-31g',maxCycles=1)}
        with self.assertRaisesRegex(ValueError,'Unconverged'):
            calculate(failed)

    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'Optional PySCF is not installed')
    def test_parallel_water(self):
        job=json.loads((ROOT/'examples/pimd-water.json').read_text())
        job.update(cores=2,memoryMB=1024)
        # Force two distinct frames, plus identical initial positions and cold audits.
        parallel=dict(job,potential=dict(job['potential'],beadWorkers=2))
        a,b=calculate(job),calculate(parallel)
        np.testing.assert_allclose(a['table']['rows'],b['table']['rows'],rtol=1.e-8,atol=1.e-6)
        for key in ('geometryEvaluations','duplicateGeometries','warmStarts','coldChecks'):
            self.assertEqual(a['statistics']['electronic'][key],b['statistics']['electronic'][key])
        for bad in [dict(parallel,cores=1),dict(parallel,memoryMB=512),
                    dict(job,potential=dict(job['potential'],beadWorkers=True))]:
            with self.assertRaises(ValueError):P['inputs'](bad)

    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'Optional PySCF is not installed')
    def test_hydrogen_same_path_after_reuse(self):
        j=traps(replicas=1,beads=4,burnIn=1,steps=4,stride=1,
                potential=dict(type='pyscf',method='RHF',basis='6-31g',toleranceHa=1.e-11))
        warm=calculate(j)
        cold=calculate({**j,'potential':dict(j['potential'],reuseDensity=False)})
        self.assertEqual(warm['statistics']['electronic']['warmStarts'],20)
        self.assertEqual(cold['statistics']['electronic']['warmStarts'],0)
        self.assertEqual(warm['statistics']['electronic']['scfCalls'],21)
        self.assertEqual(cold['statistics']['electronic']['scfCalls'],24)
        np.testing.assert_allclose(warm['table']['rows'],cold['table']['rows'],rtol=1.e-8,atol=1.e-6)

    def test_force_gradients_translation_and_verlet(self):
        box=np.array([12.,13.,14.])
        x=np.array([[[.3,.1,.2],[8.6,.6,.7],[4.4,1.,.6]],
                    [[.3,.2,.4],[8.55,.6,.8],[5.3,1.,.5]]])
        for spec in (example()['potential'],dict(type='morse',depthEV=.2,alphaInvA=1.2,reA=3.5,bonds=[[0,1],[1,2]])):
            evaluate=P['PairForces'](spec,box,64*2**20)
            initial,f=evaluate(x)
            np.testing.assert_allclose(f.sum(axis=1),0,atol=1e-14)
            for i in range(3):
                for k in range(3):
                    dx=np.zeros_like(x)
                    dx[:,i,k]=1.e-5
                    numeric=(evaluate(x-dx)[0]-evaluate(x+dx)[0])/(2.e-5)
                    np.testing.assert_allclose(numeric,f[:,i,k],atol=1.e-9,rtol=1.e-7)
            shifted=x.copy()
            shifted[:,0]+=box
            ep,fp=evaluate(shifted)
            np.testing.assert_allclose(ep,initial,atol=1.e-13)
            np.testing.assert_allclose(fp,f,atol=1.e-12)
            if spec['type']=='lj':
                self.assertEqual(evaluate.rebuilds,2)
                rc=spec['cutoffA']
                samples=np.array([[[0.,0.,0.],[r,0.,0.]] for r in [rc-1e-6,rc,rc+1e-6]])
                e,f=P['PairForces'](spec,box,64*2**20)(samples)
                np.testing.assert_allclose(e,0.,atol=1.e-12)
                np.testing.assert_allclose(f,0.,atol=1.e-7)

    def test_morse_bond(self):
        out=calculate(traps(steps=100,burnIn=50,replicas=2,probe=[0,1],
                            potential=dict(type='morse',depthEV=4.,alphaInvA=2.,reA=1.,bonds=[[0,1]])))
        self.assertTrue(.85<out['statistics']['pairMeanA']<1.2)

    def test_reject_unsafe_json(self):
        for opts in [dict(modelPath='/tmp/weights'),dict(potential={'type':'ase'}),
                     dict(potential={'type':'mace'}),dict(potential={**example()['potential'],'path':'x'}),
                     dict(repeat=[100]*3),dict(boxA=[1.,2.,3.]),dict(seed=True),dict(dtFs=float('nan')),
                     dict(probe=[0,0]),dict(steps=200000,replicas=64),dict(temperatureK=-1)]:
            with self.assertRaises(ValueError):
                calculate({**example(),**opts})
        j={**example(),'potential':{'type':'ase'}}
        for path in ['relative.model','https://invalid.invalid/a','//server/share/data']:
            with self.assertRaises(ValueError):
                P['trusted_ase'](j,'mace',path,sha256='0'*64)
        with self.assertRaisesRegex(ValueError,'SHA-256'):
            P['trusted_ase'](j,'mace',Path(__file__).resolve(),sha256='0'*64)

    def test_all_atom_stream_and_guards(self):
        j={**example(),'steps':15,'stride':2,'replicas':2,'beads':3,'burnIn':1}
        events=[]
        out=calculate(j,on_sample=events.append)
        sites=out['statistics']['sites']
        self.assertEqual(len(events),8)
        self.assertEqual(events[-1]['sites'],sites)
        self.assertEqual(sites['siteEvaluations'],17*32*2*3)
        f=sites['largestForce']
        d=sites['closestPair']
        self.assertAlmostEqual(max(a['largestForceEVPerA'] for a in out['atoms']),f['normEVPerA'])
        self.assertAlmostEqual(min(a['nearestDistanceA'] for a in out['atoms']),d['distanceA'])
        self.assertNotEqual(d['neighbor'],d['atom'])
        self.assertEqual(d['distanceA'],out['atoms'][d['atom']]['nearestDistanceA'])
        for key,value in [('maxForceEVPerA',1e-5),('minContactA',3.9)]:
            with self.assertRaisesRegex(ValueError,key):
                calculate({**j,'safety':{key:value}})
        with self.assertRaises(ValueError):
            calculate({**j,'on_sample':'fn'})
        # The nearest contact deliberately lies on the final atom, across a face
        # and outside the probe pair, in both the small and tree paths.
        for n in (4,40):
            monitor=P['SiteMonitor']({'beads':2,'replicas':1},n,np.array([2.*n,10.,10.]))
            x=np.zeros((1,2,n,3))
            x[:,:,:,0]=np.arange(n)*2.
            x[0,1,-1,0]=2*n-.01
            monitor.contacts(4,x)
            f=np.zeros_like(x)
            f[0,1,-1]=[0.,3.,4.]
            monitor.forces(4,f)
            info=monitor.worst()
            self.assertEqual(info['largestForce']['atom'],n-1)
            self.assertEqual(info['largestForce']['bead'],1)
            self.assertAlmostEqual(info['largestForce']['normEVPerA'],5.)
            self.assertAlmostEqual(info['closestPair']['distanceA'],.01)
            self.assertEqual({info['closestPair'][k] for k in ('atom','neighbor')},{0,n-1})

    def test_independent_grid_and_beads(self):
        nuclear=runpy.run_path(str(ROOT/'bridge/nuclear_path.py'))
        ref=sum(3*nuclear['reference']([0,0,3,0,0],m*nuclear['MASS'],300*nuclear['KB'],2.5,1601)[2]['energyEV']
                for m in (1.007825,2.014102))
        errors=[]
        for p in (1,8,16,32):
            result=calculate(traps(beads=p,steps=4,burnIn=0))['accuracy']
            errors.append(abs(result['finiteBeadEnergyEV']-ref))
            self.assertLess(abs(result['exactEnergyEV']-ref),1.1e-5)
        self.assertTrue(all(b<a for a,b in zip(errors,errors[1:])))
        self.assertLess(errors[-1],.0015)

    def test_pair_ase_if_installed(self):
        try:
            from ase.calculators.calculator import Calculator
        except ImportError:
            self.skipTest('Optional ASE is not installed')
        training=json.loads((ROOT/'examples/mlp-search.json').read_text(encoding='utf-8'))
        g=training['structure']
        j={**example(),'atoms':[dict(a,massU=39.948) for a in g['atoms']],'boxA':g['boxA'],
           'repeat':[2,2,2],'beads':3,'replicas':1,'burnIn':5,'steps':25,'temperatureK':20,'potential':{'type':'ase'}}
        out=P['local_pair_ase'](j,training)
        self.assertEqual(out['statistics']['sites']['siteEvaluations'],2976)
        self.assertLess(out['model']['validation']['forceRMSEEVPerA'],.007)
        self.assertEqual(len(out['model']['trainingInputSHA256']),64)
        j['atoms'][1].update(y=1.,z=1.)
        with self.assertRaisesRegex(ValueError,'extrapolate'):
            P['local_pair_ase'](j,training)

    def test_real_ase_if_installed(self):
        try:
            from ase.calculators.lj import LennardJones
        except ImportError:
            self.skipTest('Optional ASE is not installed')
        j={**example(),'potential':{'type':'ase'},'beads':3,'replicas':1,'burnIn':3,'steps':10,'stride':2}
        prepared=P['inputs'](j,True)
        lj=LennardJones(epsilon=.0103,sigma=3.4,rc=4.9)
        force=P['ase_forces'](lj,['Ar','Ar'],np.array([12.,12.,12.]))
        xyz=np.array([[[0.,0.,0.],[8.,0.,0.]]])
        e,f=force(xyz)
        val=lambda r:4*.0103*((3.4/r)**12-(3.4/r)**6)
        self.assertAlmostEqual(e[0],val(4.)-val(4.9))
        self.assertAlmostEqual(f[0,0,0],-(val(4.00001)-val(3.99999))/2.e-5)
        out=P['simulate'](prepared,lj)
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(2) as pool:
            with self.assertRaises(ValueError): P['ase_forces']([lj,lj],['Ar','Ar'],None,pool)
            calculators=[LennardJones(epsilon=.0103,sigma=3.4,rc=4.9) for _ in range(2)]
            other=P['simulate'](prepared,calculators,pool=pool)
            np.testing.assert_allclose(out['table']['rows'],other['table']['rows'],rtol=0,atol=1.e-12)
        self.assertEqual(out['statistics']['configurationsEvaluated'],42)
        self.assertTrue(np.isfinite(out['statistics']['energyEV']))


if __name__=='__main__':
    unittest.main()
