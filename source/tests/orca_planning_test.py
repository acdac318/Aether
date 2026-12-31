"""No network, ORCA or production records. Forecasting fixtures only."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bridge'))
import orca_planning as p
from orca_controller import Controller, digest, encoded


def request():
    limits = dict(jobs=2, cpus=8, perJobCpus=8, memoryMiB=8192, storageBytes=50000,
                  generations={'test':3})
    groups = []
    history = []
    for name in ('a','b','c'):
        model = digest(name.encode())
        features = dict(site='sim', task='freq' if name=='c' else 'sp',
                        method='test', basis='test', openShell=True, grid='test',
                        solvent='none', seeded=True, atoms=5, electrons=10,
                        basisFunctions=64, scfIterations=15)
        deps = {'a':'verified','b':'verified'} if name=='c' else {}
        variants = []
        for cpu, seconds in ((4, 45), (8, 30)):
            key = digest((name+str(cpu)).encode())
            task = dict(id=name, generation='test', cpus=cpu, memoryMiB=1024*cpu,
                        reserveBytes=10000, minutes=1, requires=['target','stability'],
                        depends=deps, inputKey=key)
            variants.append(dict(modelSHA256=model, task=task))
            for i in range(3):
                history.append(dict(sampleId=f'{name}-{cpu}-{i}', outcome='verified',
                                    modelSHA256=model, features=features.copy(), inputKey=key,
                                    wallSeconds=seconds+i-1, waitSeconds=5, cpuSeconds=seconds*cpu,
                                    peakMiB=900*cpu, storageBytes=9000, cpus=cpu))
        groups.append(dict(features=features, modelSHA256=model, variants=variants))
    return dict(limits=limits, groups=groups, history=history, max_queue_seconds=10,
                max_core_minutes=30, free_bytes=40000)


class PlannerTest(unittest.TestCase):
    def test_joint_choice_and_controller(self):
        data = request()
        before = encoded(data)
        result = p.plan_study(**data)
        self.assertEqual(before, encoded(data))
        self.assertEqual(result['state'], 'review')
        self.assertEqual([j['cpus'] for j in result['plan']], [4,4,8])
        for group, job in zip(data['groups'], result['plan']):
            self.assertIn(job, [v['task'] for v in group['variants']])
        self.assertEqual(result['reservedCoreMinutes'], 22)
        sim = result['forecast']
        self.assertEqual(sim['elapsedSeconds'], 85)
        self.assertEqual([j['submitSeconds'] for j in sim['schedule']], [0,0,50])
        self.assertEqual((sim['peakJobs'],sim['peakCpus'],sim['peakMemoryMiB']), (2,8,8192))
        with tempfile.TemporaryDirectory() as tmp:
            study = Controller.from_prediction(Path(tmp)/'ledger', result)
            self.assertEqual(study.sha, result['planSHA256'])
            self.assertEqual(study.monitor()['history'], [])
            result['plan'][0]['minutes'] = 99
            with self.assertRaisesRegex(ValueError, 'Allocation changed'):
                Controller.from_prediction(Path(tmp)/'modified', result)
            self.assertFalse((Path(tmp)/'modified').exists())

    def test_core_minutes_and_retention(self):
        data = request()
        data['max_core_minutes'] = 18
        self.assertEqual([j['cpus'] for j in p.plan_study(**data)['plan']], [4,4,4])
        for key, value in [('max_core_minutes',17), ('free_bytes',29999)]:
            result = p.plan_study(**dict(data, **{key:value}))
            self.assertEqual(result['state'], 'budget')
            self.assertIsNone(result['plan'])

    def test_queue_memory_jobs_and_disk(self):
        data = request()
        self.assertEqual(p.plan_study(**dict(data, max_queue_seconds=4))['state'], 'blocked')
        data['limits']['jobs'] = 1
        self.assertEqual([j['cpus'] for j in p.plan_study(**data)['plan']], [8,8,8])
        data['limits'].update(jobs=2, memoryMiB=6000)
        self.assertEqual(p.plan_study(**data)['forecast']['peakJobs'],1)
        for field, value, reason in [('storageBytes',10001,'storage'),('peakMiB',4097,'ram')]:
            data = request()
            data['history'][0][field] = value
            self.assertIn(dict(id='a',cpus=4,reason=reason),p.plan_study(**data)['excluded'])

    def test_calibration_and_mixed_evidence(self):
        data = request()
        for r in data['history'][:6]:
            r['features']['openShell'] = False
        result = p.plan_study(**data)
        self.assertEqual(result['state'],'calibration')
        self.assertEqual(len(result['calibration']),2)
        self.assertIsNone(result['plan'])
        with self.assertRaisesRegex(ValueError,'No allocation'):
            Controller.from_prediction('unused', result)
        data = request()
        data['history'].append(data['history'][0])
        with self.assertRaisesRegex(ValueError, 'measurement'):
            p.plan_study(**data)

    def test_failed_deck_excluded(self):
        data = request()
        for index, fail in [(0,'TIMEOUT'),(3,'OUT_OF_MEMORY')]:
            data['history'].append(dict(data['history'][index], sampleId=fail, outcome=fail))
        result = p.plan_study(**data)
        self.assertEqual(result['state'],'blocked')
        self.assertTrue(all(v['reason']=='prior-resource-failure' for v in result['excluded']))

    def test_scientific_drift_and_dependencies(self):
        for field, value in [('requires',[]),('depends',{'a':'unstable'}),('id','d')]:
            data = request()
            data['groups'][-1]['variants'][0]['task'][field] = value
            with self.assertRaisesRegex(ValueError,'conditions'):
                p.plan_study(**data)
        data = request()
        data['groups'][0]['variants'][0]['modelSHA256'] = 'f'*64
        with self.assertRaisesRegex(ValueError, 'model'):
            p.plan_study(**data)
        data = request()
        for variant in data['groups'][0]['variants']:
            variant['task']['depends'] = {'c':'verified'}
        with self.assertRaisesRegex(ValueError,'dependencies'):
            p.plan_study(**data)

    def test_bounded_search(self):
        result = p.plan_study(**request(), search_limit=7)
        self.assertEqual(result['state'],'search-limit')
        self.assertEqual(result['combinations'],8)
        self.assertIsNone(result['plan'])


if __name__ == '__main__':
    unittest.main()
