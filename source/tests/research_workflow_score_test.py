"""Offline integrity tests for the end-to-end research benchmark. No model calls."""
import hashlib
import json
from pathlib import Path
import runpy
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(ROOT/'tools/research_benchmark.py'))
arms=api['ARMS']


def put(root,name,data):
    path=root/name
    raw=json.dumps(data,allow_nan=False,sort_keys=True).encode()
    path.write_bytes(raw)
    return dict(path=name,sha256=hashlib.sha256(raw).hexdigest())


class Fixture:
    def __init__(self,root,target=1.,calculation=None,replay=None):
        self.root=root
        self.input=put(root,'input.json',dict(fixture=True,task='RHF/STO-3G H2 0.74 Angstrom' if replay else 'test scalar'))
        self.control=dict(model='fixture',version='1',budget=dict(maxCores=1),hardware='local-fixture',
                          verifier='test verifier',network='off',timeout=20)
        self.target=dict(task='test',inputPath='input.json',inputSHA256=self.input['sha256'],metric='energy',unit='Ha',
                         reference=target,tolerance=1e-9)
        self.plan=dict(format='aether.workflow-evaluation.v1',fixture=True,seeds=[1,2,3,4,5],
                       tasks=[self.target],**self.control)
        self.pin=put(root,'protocol.json',self.plan)['sha256']
        self.stages={}
        for i,key in enumerate(api['STAGES']):
            obj=dict(fixture=True,stage=key)
            if key=='calculation' and calculation:obj.update(source=calculation)
            if key=='conclusion':obj.update(value=target,unit='Ha',metric='energy')
            if key=='reproduction':
                obj.update(value=replay['energyHa'] if replay else target,unit='Ha',metric='energy',source=replay)
            ref=self.input if key=='inputGeneration' else put(root,key+'.json',obj)
            self.stages[key]=dict(**ref,state='verified',startSeconds=i,endSeconds=i+1)
        for key in ('recovery','additionalCalculation'):
            self.stages[key].update(state='notRequired',reason='No intervention in fixture')

    def trial(self,arm,seed,status='complete',**kwargs):
        stages=self.stages.copy() if status=='complete' else {'intake':self.stages['intake']}
        result=dict(**self.control,status=status,protocolSHA256=self.pin,task='test',seed=seed,arm=arm,
                    inputSHA256=self.target['inputSHA256'],wallSeconds=20 if status=='timeout' else 13,
                    cpuSeconds=1,tokens=0,humanInterventions=0,stages=stages)
        result.update(kwargs)
        return put(self.root,'trial-%s-%s.json'%(arm,seed),result)

    def score(self,refs):
        return api['compare_workflows'](refs,self.root/'protocol.json',self.pin)


class ResearchScore(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.f=Fixture(Path(tmp.name))

    def test_all_planned_slots_censoring_and_cost(self):
        refs=[self.f.trial(a,i+1,s) for a in arms for i,s in enumerate(('complete','failed','stopped','timeout'))]
        result=self.f.score(refs)
        self.assertIn('fixture only',result['scope'])
        self.assertEqual(len(result['trials']),20)
        for row in result['arms'].values():
            self.assertEqual(row['planned'],5)
            self.assertEqual(row['completionFraction'],.2)
            self.assertEqual(row['outcomes']['missing'],1)
            self.assertEqual(row['outcomes']['timeout'],1)
            self.assertIsNone(row['medianToVerifiedSeconds'])
            self.assertIsNone(row['p95ToVerifiedSeconds'])
            self.assertAlmostEqual(row['deadlinePenalizedMeanSeconds'],18.6)
            self.assertEqual(row['resources']['wallSeconds'],dict(observed=4,observedTotal=59.))
            self.assertEqual(row['stages']['recovery']['notRequired'],1)

    def test_incomplete_unverified_timeout_and_parallel_stages(self):
        self.f.stages['figure'].update(startSeconds=0,endSeconds=10)
        refs=[self.f.trial('model',i) for i in (1,2,3)]
        refs.append(self.f.trial('model',4,wallSeconds=21))
        del self.f.stages['convergence']
        refs.append(self.f.trial('model',5))
        report=self.f.score(refs)['arms']['model']
        self.assertEqual((report['medianToVerifiedSeconds'],report['outcomes']['timeout'],
                         report['outcomes']['unverified']),(13,1,1))

    def test_numerical_and_replay_guards(self):
        for key,unit,value in [('conclusion','eV',1.),('reproduction','Ha',1.01),('conclusion','Ha',False)]:
            with self.subTest(key=key):
                item=self.f.stages[key]
                prev=item.copy()
                item.update(put(self.f.root,'wrong.json',dict(metric='energy',unit=unit,value=value)))
                out=self.f.score([self.f.trial('model',1)])
                self.assertEqual(out['arms']['model']['outcomes']['unverified'],1)
                self.f.stages[key]=prev

    def test_pin_duplicate_evidence_and_control_guards(self):
        t=self.f.trial('model',1)
        with self.assertRaises(ValueError):self.f.score([t,t])
        with self.assertRaises(ValueError):self.f.score([dict(t,path='../denied.json')])
        for control in [dict(version='2'),dict(timeout=30),dict(network='on'),dict(inputSHA256='0'*64),
                        dict(tokens=-1),dict(protocolSHA256='0'*64)]:
            with self.assertRaises(ValueError):self.f.score([self.f.trial('model',1,**control)])
        t=self.f.trial('model',1)
        put(self.f.root,'figure.json',dict(changed=True))
        with self.assertRaisesRegex(ValueError,'digest'):self.f.score([t])
        put(self.f.root,'protocol.json',dict(self.f.plan,timeout=5))
        with self.assertRaisesRegex(ValueError,'pin'):self.f.score([])

    def test_old_scoring_contract(self):
        rows=[dict(**self.f.control,arm=arm,task='task',inputSHA256='0'*64,seed=1,evidence='fixture',
                   reviewer='fixture',reference=1.,unit='Ha',value=1.,**{k:1 for k in api['MEASURE']+api['RUBRIC']})
              for arm in arms]
        self.assertEqual(len(api['compare'](rows)),4)
        with self.assertRaises(ValueError):api['compare'](rows[1:])

    def test_missing_receipts_and_wrong_input(self):
        with self.assertRaisesRegex(ValueError,'No reviewer receipts'):self.f.score([])
        self.f.stages['reproduction'].update(self.f.stages['conclusion'])
        row=self.f.trial('model',1)
        self.assertEqual(self.f.score([row])['arms']['model']['outcomes']['unverified'],1)
        put(self.f.root,'input.json',dict(changed=True))
        with self.assertRaisesRegex(ValueError,'digest'):self.f.score([row])


if __name__=='__main__':unittest.main()
