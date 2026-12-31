"""Small Study runtime checks, using disposable ledgers only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch
import json, os, runpy, tempfile, time, unittest
root=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(root/'bridge/study_api.py'))
Study=api['Study']
job=dict(kind='pyscf',method='rhf',basis='sto-3g',cores=1,memoryMB=512,
         atoms=[dict(el='H',x=0.,y=0.,z=z) for z in (0.,.74)])

class Runtime(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path=folder.name
        self.s=Study('test',self.path)
        self.globals=self.s.resume.__globals__

    def test_preflight_and_unchanged_failure(self):
        invalid=dict(job,multiplicity=2)
        with patch('subprocess.run',side_effect=AssertionError('engine started')):
            self.assertEqual(self.s.preflight([invalid])[0]['status'],'invalid')
            first=self.s.run(invalid)
            self.assertEqual(first['failureClass'],'input')
            self.assertEqual(first['id'],self.s.run(invalid)['id'])
            with self.assertRaises(ValueError):self.s.retry(first['id'])
        self.assertEqual(len(list(self.s.monitor())),1)
        with patch.dict(self.globals,_worker=lambda q,s:dict(energyHa=-1.,converged=True)):
            fixed=self.s.retry(first['id'],dict(multiplicity=1))
            self.assertEqual(fixed['retryOf'],first['id'])
            self.assertEqual(fixed['status'],'complete')

    def test_concurrent_clients_and_reopen(self):
        a=self.s
        b=Study('test',self.path)
        limits=dict(maxNew=1,maxRetries=0,wallSeconds=100,reserveSeconds=20,cpuCoreSeconds=30)
        a.budget(limits)
        ids=a.plan([job,dict(job,basis='3-21g')]).ids
        calls=[]
        def worker(q,t):
            calls.append(t)
            time.sleep(.04)
            return dict(energyHa=-1.,converged=True)
        with patch.dict(self.globals,_worker=worker),ThreadPoolExecutor(2) as executor:
            list(executor.map(lambda arg:arg[0].resume([arg[1]]),zip([a,b],ids)))
            self.assertEqual(len(calls),1)
            self.assertTrue(0<calls[0]<=30)
            self.assertEqual(sorted(x['status'] for x in a.monitor()),['complete','pending'])
            self.assertFalse(b.budget()['leases'])
            c=Study('test',self.path)
            c.resume(ids)
            self.assertEqual(c.budget(limits)['starts'],1)
            self.assertEqual(len(calls),1)
            with self.assertRaises(ValueError):c.budget(dict(limits,maxNew=2))
            self.assertGreater(c.budget()['coreSeconds'],0.)

    def test_caps_time_reserve_no_lease_leak(self):
        with self.assertRaises(ValueError):self.s.budget(dict(allowRemote=True))
        with self.assertRaises(ValueError):self.s.budget(dict(wallSeconds=1,reserveSeconds=1))
        self.s.budget(dict(wallSeconds=10,reserveSeconds=5,maxRetries=0))
        with patch.dict(self.globals,_worker=lambda q,t:{}):
            r=self.s.run(job)
            self.assertEqual(r['failureClass'],'incomplete')
            self.assertEqual(self.s.retry(r['id'])['status'],'pending')
        with patch('time.time',return_value=self.s.budget()['started']+6):
            self.assertEqual(self.s.run(dict(job,basis='3-21g'))['status'],'pending')
        self.assertFalse(self.s.budget()['leases'])

    def test_parallel_trace(self):
        def worker(q,t):
            time.sleep(.12)
            return dict(energyHa=-1.,converged=True)
        with patch.dict(self.globals,_worker=worker,_host_limits=lambda:(4,8192)):
            with self.s.phase('verification'):
                self.s.resume(self.s.plan([job,dict(job,basis='3-21g')]).ids,workers=2)
            doc=self.s.timing(trace=True)
        self.assertEqual(len(doc['traceEvents']),3)
        self.assertLess(doc['jobActiveSeconds'],doc['jobSumSeconds'])
        self.assertLessEqual(doc['criticalJobPathSeconds'],doc['jobActiveSeconds']+1e-6)
        self.assertEqual(doc['phases'][0]['status'],'complete')
        self.assertIsNone(doc['workerCpuSeconds'])
        json.dumps(doc,allow_nan=False)

    def test_recovery_preserves_physics_and_warning(self):
        def attempt(q,t):
            if 'adaptiveSCF' not in q['pyscf']:
                raise ValueError('SCF did not converge. Stages: CDIIS 100')
            return dict(energyHa=-1.,converged=True,spinSquare=.3)
        with patch.dict(self.globals,_worker=attempt):
            q=dict(job,pyscf={'convTol':1e-11})
            key=self.s.run(q)['id']
            self.assertEqual(self.s.recover_scf(key)['started'],0)
            report=self.s.recover_scf(key,max_new=1)
            self.assertEqual(report['state'],'review')
            self.assertEqual(report['attempts'][0]['observations'],['spin-expectation-review'])
            self.assertEqual(self.s.get(report['attempts'][0]['id'])['input'],
                dict(q,pyscf=dict(convTol=1e-11,adaptiveSCF=True)))
            self.assertEqual(self.s.get(key)['status'],'failed')
            self.assertEqual(self.s.recover_scf(key,max_new=1)['started'],0)

    def test_recovery_advances_after_reopen(self):
        calls=[]
        def worker(q,t):
            opts=q.get('pyscf',{})
            calls.append(opts)
            if not opts.get('newton'):
                raise ValueError('SCF did not converge. Stages: CDIIS 100')
            return dict(energyHa=-1.,converged=True)
        self.s.budget(dict(maxNew=3,maxRetries=2))
        with patch.dict(self.globals,_worker=worker):
            key=self.s.run(job)['id']
            first=self.s.recover_scf(key,max_new=1)
            self.assertEqual(first['state'],'unresolved')
            resumed=Study('test',self.path)
            second=resumed.recover_scf(key,max_new=1)
            self.assertEqual(second['state'],'numerically-converged')
            self.assertEqual(second['started'],1)
            self.assertEqual(second['attempts'][0]['id'],first['attempts'][0]['id'])
            self.assertEqual(resumed.recover_scf(key,max_new=2)['started'],0)
            self.assertEqual(calls,[{},dict(adaptiveSCF=True),dict(newton=True)])
            self.assertEqual(resumed.budget()['retries'],2)

    def test_invalid_timing_settles_lease(self):
        self.s.budget(dict(wallSeconds=60,maxNew=6))
        for ex in (dict(scfCalls=float('nan')),dict(stages=[dict(cycles=float('inf'))]),
                   dict(stages=[dict(seconds=float('nan'))]),dict(stages=[dict(seconds=-1)]),
                   dict(stages=[dict(seconds=1e308)]*2),dict(stages=[None])):
            with self.subTest(ex=ex),patch.dict(self.globals,
                    _worker=lambda q,t:dict(energyHa=-1.,converged=True,execution=ex)):
                r=self.s.run(job,force=True)
                self.assertEqual(r['status'],'failed')
                self.assertEqual(r['failureClass'],'incomplete')
                self.assertFalse(self.s.budget()['leases'])
        self.assertEqual(self.s.timing()['failed'],6)

    def test_interruption_uses_retry_budget(self):
        self.s.budget(dict(maxNew=2,maxRetries=0))
        key=self.s.plan([job]).ids[0]
        def interrupt(q,t):raise KeyboardInterrupt()
        with patch.dict(self.globals,_worker=interrupt):
            with self.assertRaises(KeyboardInterrupt):
                self.s.resume([key])
            resumed=Study('test',self.path)
            row=resumed.resume([key]).records[0]
            self.assertEqual(row['status'],'pending')
            self.assertNotIn('started',row)
            self.assertEqual(row['interruptions'],1)
            self.assertEqual(resumed.budget()['starts'],1)
            self.assertFalse(resumed.budget()['leases'])
            self.assertTrue(any(e['category']=='interrupted-worker' and e['text']['id']==key
                                for e in resumed.events()))

    def test_profile_workflow(self):
        s=Study('profile',self.path,profile=True)
        spec=dict(goal='H2 energy scan',steps=[
            dict(id='a',skill='rhf',input=job),
            dict(id='b',skill='rhf',after=['a'],input=dict(job,basis='3-21g'))])
        with self.assertRaises(ValueError):s.workflow(spec,workers=2,reuse_worker=True)
        out=s.workflow(spec,max_new=2,reuse_worker=True)
        self.assertEqual(out['state'],'complete',out)
        records=list(s.monitor())
        self.assertEqual([r['workerPoint'] for r in records],[1,2])
        self.assertTrue(all(r['timing']['functions']['get_fock']['calls']>0 for r in records))
        trace=s.timing(trace=True)
        self.assertEqual(trace['workerCpuSamples'],2)
        self.assertAlmostEqual(trace['criticalJobPathSeconds'],trace['jobSumSeconds'],places=5)
        self.assertAlmostEqual(records[0]['metrics']['energyHa'],-1.1167593073964,places=9)

    def test_real_metric_and_replay(self):
        from pyscf import gto,scf,lib
        import numpy as np
        engine=api['module']('jobs')
        xyz='N 0 0 0; H .94 0 -.3; H -.47 .815 -.3; H -.47 -.815 -.3'
        atoms=[dict(el=e,x=float(x),y=float(y),z=float(z)) for e,x,y,z in map(str.split,xyz.split(';'))]
        with lib.with_omp_threads(1):
            q=dict(job,task='opt',charge=0,multiplicity=1,pyscf=dict(convTol=1e-10),atoms=atoms)
            q.pop('kind')
            with patch.dict(os.environ,AETHER_OPT_METRIC='identity'):old=engine['run'](q,verbose=0)
            with patch.dict(os.environ,AETHER_OPT_METRIC='auto'):new=engine['run'](q,verbose=0)
            self.assertLessEqual(new['execution']['scfCalls'],old['execution']['scfCalls'])
            self.assertAlmostEqual(old['energy'],new['energy'],places=8)
            self.assertLessEqual(new['maxGradientHaBohr'],3e-5)
            final=gto.M(atom=[(a['el'],[a[k] for k in 'xyz']) for a in new['atoms']],verbose=0,basis='sto-3g')
            cold=scf.RHF(final)
            cold.chkfile=None
            cold.conv_tol=1e-12
            cold.kernel()
            self.assertTrue(cold.converged)
            self.assertLess(abs(cold.e_tot-new['energy']),1e-9)
            self.assertLessEqual(np.max(abs(cold.nuc_grad_method().kernel())),3e-5)
            self.assertEqual([o['occupation'] for o in new['orbitals']],cold.mo_occ.tolist())
            metric=engine['_bond_metric'](final,np.zeros(12))
            self.assertGreater(np.min(np.linalg.eigvalsh(metric)),0)
            self.assertIsNone(engine['_bond_metric'](final,np.ones(12)))
            separated=gto.M(atom='H 0 0 0; H 0 0 .74; H 0 0 4; H 0 0 4.74',basis='sto-3g',verbose=0)
            self.assertIsNone(engine['_bond_metric'](separated,np.zeros(12)))
