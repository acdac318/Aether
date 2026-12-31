"""Paired molecular NEO must use D−H, preserve states, and never read arbitrary files over MCP."""
import copy, json, runpy, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

root=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(root/'bridge/study_api.py'))
sample=json.loads((root/'examples/static-hd.json').read_text())
h2=dict(sample,basis='sto-3g')

class StaticPair(unittest.TestCase):
    def setUp(self):
        scratch=tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.path=Path(scratch.name)
        self.s=api['Study']('pairs',self.path)
        self.globals=self.s._run_claim.__globals__

    def test_invalid_before_launch(self):
        variants=[dict(sites=[1,2]),dict(sites=[2,2]),dict(sites=[0]),dict(charge=1),
            dict(molecule=[sample['molecule'][0]]*2),dict(basis=['sto-3g','STO-3G']),
            dict(method='NEO-DFT',functional='pbe0',epc='epc17-2'),dict(method='NEO-DFT'),
            dict(target_accuracy=.1),dict(target_accuracy='0.1 kcal'),dict(observable='KIE'),
            dict(method='NEO-HF',functional='pbe0'),dict(max_cycle=1),dict(basis='not-a-basis'),
            dict(molecule=[dict(a,unit='bohr') for a in sample['molecule']])]
        with patch('subprocess.run',side_effect=AssertionError('unexpected worker')):
            for change in variants:
                with self.subTest(change=change),self.assertRaises(ValueError):
                    self.s.compare_isotopes(**dict(h2,**change),max_new=1)
        self.assertEqual(len(list(self.s.monitor())),0)

    def test_one_budget_and_reopen(self):
        xyz=self.path/'molecule.xyz'
        xyz.write_text("2\nangstrom\nH 0 0 0\nH 0 0 .74\n")
        self.s.budget(dict(wallSeconds=120,maxNew=2,maxRetries=0,maxCores=1))
        opts=dict(sample,basis=['sto-3g','6-31g'],target_accuracy='0.0001 eV')
        one=self.s.compare_isotopes(**dict(opts,molecule=xyz),max_new=1)
        self.assertEqual(one['state'],'paused')
        self.assertIsNone(one['sampledControlsPass'])
        self.assertEqual(len(one['samples']),1)
        self.assertAlmostEqual(one['targetMeV'],.1)
        again=api['Study']('pairs',self.path)
        out=again.compare_isotopes(**opts,max_new=1)
        self.assertEqual(out['state'],'complete',out)
        self.assertEqual(out['started'],1)
        self.assertEqual(out['physicalConvergence'],'unresolved')
        self.assertEqual(out['sampledControlsPass'],out['sampledSpreadMeV']<=.1)
        self.assertEqual(out['samples'][0]['digest'],one['samples'][0]['digest'])
        self.assertEqual(again.compare_isotopes(**opts,max_new=1)['started'],0)
        self.assertEqual(again.budget()['starts'],2)
        for item in out['samples']:
            r=again.get(item['id'])
            self.assertEqual(item['deltaMeV'],r['metrics']['deltaEnergyMeV'])
            z=r['result']
            self.assertAlmostEqual((z['D']['energyHa']-z['H']['energyHa'])*27211.386245981,item['deltaMeV'],places=10)
            # A broken pair must not produce an accepted observation.
            for key,val in [('deltaEnergyMeV',-item['deltaMeV']),('converged',False)]:
                bad=copy.deepcopy(z)
                if key=='converged':bad['D'][key]=val
                else:bad[key]=val
                self.assertTrue(api['_checks']()['rejection'](r['input'],bad))

    def test_direct_energy_and_density(self):
        for options in [h2,dict(h2,method='NEO-DFT',functional='pbe0',epc='none')]:
            results=[]
            for use in (True,False):
                r=self.s.compare_isotopes(**dict(options,reuse=use),max_new=1)
                self.assertEqual(r['state'],'complete',r)
                results.append(self.s.get(r['samples'][0]['id'])['result'])
            a,b=results
            self.assertNotEqual(a['sharedClampedReference'],b['sharedClampedReference'])
            self.assertAlmostEqual(a['deltaEnergyMeV'],b['deltaEnergyMeV'],places=6)
            for t in 'HD':
                self.assertLess(abs(a[t]['energyHa']-b[t]['energyHa']),2e-10)
                self.assertLess(abs(a[t]['nuclei'][0]['rmsA']-b[t]['nuclei'][0]['rmsA']),1e-9)

    def test_series_worker_matches_fresh(self):
        samples=[]
        for reuse in (False,True):
            s=api['Study'](str(reuse),self.path)
            out=s.compare_isotopes(**dict(sample,basis=['sto-3g','6-31g']),reuse_worker=reuse,max_new=2)
            self.assertEqual(out['state'],'complete',out)
            samples.append([p['deltaMeV'] for p in out['samples']])
            if reuse:
                self.assertEqual([s.get(p['id'])['workerPoint'] for p in out['samples']],[1,2])
            stats=s.timing()
            self.assertEqual(stats['completedNeoPairs'],2)
            self.assertEqual(stats['clampedReferences'],2)
            self.assertGreater(stats['neoOuterSteps'],0)
            self.assertEqual(stats['scfSamples'],0)
        for a,b in zip(*samples):
            self.assertLess(abs(a-b),1e-6)

    def test_recovery_only_changes_cycle_cap(self):
        calls=[]
        def stall(q,*args):
            calls.append(q)
            raise ValueError('Coupled NEO densities did not converge. Increase maxCycle or check geometry.')
        with patch.dict(self.globals,_worker=stall):
            self.s.compare_isotopes(**h2,max_new=1)
            self.assertEqual(len(calls),1)
            second=self.s.compare_isotopes(**h2,max_new=2)
            self.assertEqual(second['state'],'failed')
            self.assertEqual(second['samples'],[])
            self.assertEqual(second['started'],1)
            self.assertEqual(calls[1],dict(calls[0],maxCycle=200))
            self.assertEqual(self.s.compare_isotopes(**h2,max_new=2)['started'],0)
            self.assertEqual(len(calls),2)
            a,b=second['attempts']
            self.assertEqual(self.s.get(b['id'])['retryOf'],a['id'])
