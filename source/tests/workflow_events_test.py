"""Integration tests against real SQLite ledgers with controlled worker signals."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch
import json
import platform
import runpy
import tempfile
import threading
import unittest

ROOT = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(ROOT/'bridge/study_api.py'))
Study = api['Study']


def step(name, r, *after, cores=1, memory=512):
    job = dict(kind='pyscf', method='rhf', task='sp', basis='sto-3g', cores=cores,
               memoryMB=memory, atoms=[dict(el='H', x=0, y=0, z=z) for z in (0.,r)])
    return dict(id=name, after=list(after), input=job, skill='rhf')


class Events(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.study = Study('event tests', folder.name, timeout=8)
        self.calls = []
        self.effects = {}
        patcher = patch.dict(Study.workflow.__globals__,
                             _worker=self.worker, _host_limits=lambda:(4,4096))
        patcher.start()
        self.addCleanup(patcher.stop)

    def worker(self, q, seconds):
        r = q['atoms'][1]['z']
        self.calls.append(r)
        if r in self.effects:
            self.effects[r]()
        return dict(energyHa=-1.,converged=r != .95)

    def flow(self,*steps,budget=20,**kwargs):
        return self.study.workflow(dict(goal='RHF dissociation',steps=list(steps)),
                                   max_new=budget,workers=2,**kwargs)

    def test_child_runs_before_other_parent_finishes(self):
        a, b, c = threading.Event(), threading.Event(), threading.Event()
        self.effects[.70] = lambda:(a.set(), self.assertTrue(c.wait(4)))
        self.effects[.71] = lambda:(self.assertTrue(a.wait(4)), b.set())
        self.effects[.72] = lambda:(self.assertTrue(b.is_set()), c.set())
        out = self.flow(step('A',.70), step('B',.71), step('C',.72,'B'),
                        step('join',.73,'A','C','A'))
        self.assertEqual(out['state'],'complete',out)
        self.assertEqual(list(out['results']),['A','B','C','join'])
        job = lambda name:out['results'][name]['id']
        self.assertEqual(self.study.get(job('C'))['dependencies'],[job('B')])
        self.assertEqual(self.study.get(job('join'))['dependencies'],[job('A'),job('C')])

    def test_unreleased_no_records_and_hit_does_not_consume_budget(self):
        a = step('A', .72)
        self.flow(a,budget=1)
        out = self.flow(a,step('A2',.72),step('B',.73,'A','A2'),step('C',.74,'B'),budget=1)
        self.assertEqual(self.calls,[.72,.73])
        self.assertEqual(out['remaining'],['C'])
        self.assertEqual(len(list(self.study.monitor())),2)
        self.assertTrue(out['results']['A']['reused'])
        self.assertFalse(out['results']['B']['reused'])
        out = self.study.workflow({'resume':out['workflow']},max_new=1)
        self.assertEqual(out['state'],'complete',out)
        self.assertEqual(self.calls,[.72,.73,.74])

    def test_alias_and_last_release_on_final_token(self):
        out = self.flow(step('A',.8),step('alias',.8),step('post',.8,'alias'),budget=1)
        self.assertEqual(out['state'],'complete',out)
        self.assertEqual(self.calls,[.8])
        self.assertEqual([entry['reused'] for entry in out['results'].values()],[False,True,True])

    def test_backfill(self):
        started, backfilled = threading.Event(), threading.Event()
        self.effects[.70] = lambda:(started.set(), self.assertTrue(backfilled.wait(4)))
        self.effects[.72] = lambda:(self.assertTrue(started.wait(4)), backfilled.set())
        out = self.flow(step('A',.70),step('wide',.71,cores=2),step('small',.72),
                        max_cores=2,max_memory_mb=1024)
        self.assertEqual(out['state'],'complete',out)
        self.assertEqual(self.calls[-1],.71)

    def test_live_external_claim_no_worker_charge(self):
        first = step('held', .7)
        key = self.study.plan([first['input']]).ids[0]
        claim = self.study._claim(key)
        with ThreadPoolExecutor(max_workers=1) as pool:
            started = threading.Event()
            self.effects[.7] = lambda: self.assertTrue(started.wait(4))
            self.effects[.71] = started.set
            future = pool.submit(self.study._run_claim,claim)
            out = self.flow(first,step('other',.71),step('after',.72,'held'),budget=2)
            future.result(timeout=5)
        self.assertEqual(out['state'],'complete',out)
        self.assertTrue(out['results']['held']['reused'])
        self.assertCountEqual(self.calls,[.7,.71,.72])
        schedule = [e['text'] for e in self.study.events() if e['category']=='local_schedule'][-1]
        self.assertEqual((schedule['subscribedJobs'],schedule['startedJobs']),(1,2))

    def test_failed_and_excluded_do_not_release_children(self):
        def fail():
            raise RuntimeError('controlled worker failure')
        self.effects[.85] = fail
        out = self.flow(step('bad',.85),step('blocked',.7,'bad'),
                        step('unconverged',.95),step('blocked2',.71,'unconverged'),
                        step('good',.8),step('ok',.75,'good'))
        self.assertEqual(out['state'],'blocked')
        self.assertEqual(out['remaining'],['blocked','blocked2'])
        self.assertEqual(out['results']['ok']['status'],'complete')
        self.assertCountEqual(self.calls,[.85,.95,.8,.75])

    def test_exhausted_claim_pauses_once(self):
        with patch.object(self.study,'_claim',return_value=None) as claim:
            out = self.flow(step('A',.72),step('B',.7,'A'))
        self.assertEqual(claim.call_count,1)
        self.assertEqual(out['state'],'paused')
        self.assertEqual(out['remaining'],['A','B'])
        self.assertFalse(self.calls)

    def test_preflight_checks_future_steps(self):
        with self.assertRaises(ValueError):
            self.flow(step('A',.71),step('too-large',.8,'A',memory=4096),max_memory_mb=1024)
        self.assertFalse(list(self.study.monitor()))
        self.assertFalse(self.calls)

    def test_implicit_retry_including_resumed_workflow_respects_limit(self):
        self.study.budget(dict(maxRetries=0,maxNew=10))
        bad=step('bad',.95)
        first=self.flow(bad)
        self.assertEqual(first['state'],'blocked')
        again=self.study.workflow(dict(resume=first['workflow']),max_new=1)
        self.assertEqual(again['state'],'paused')
        self.assertEqual(self.study.run(bad['input'],force=True)['status'],'pending')
        self.assertEqual(self.calls,[.95])
        self.assertEqual(self.study.budget()['starts'],1)
        other=self.flow(bad,step('fresh',.80))
        self.assertEqual(other['remaining'],['bad'])
        self.assertEqual(other['results']['fresh']['status'],'complete')
        self.assertEqual(self.calls,[.95,.80])

    def test_repeat_worker_failure_charges_one_retry(self):
        self.study.budget(dict(maxRetries=1,maxNew=10))
        q=step('bad',.88)['input']
        def fail():
            raise RuntimeError('controlled worker interruption')
        self.effects[.88]=fail
        first=self.study.run(q)
        again=self.study.run(q)
        self.assertEqual(again['retryOf'],first['id'])
        self.assertEqual(self.study.run(q)['status'],'pending')
        self.assertEqual(self.calls,[.88,.88])
        self.assertEqual(self.study.budget()['retries'],1)

    def orphan(self,step_spec):
        key=self.study.plan([step_spec['input']]).ids[0]
        self.study._claim(key)
        with self.study.db() as c:
            c.execute('UPDATE jobs SET owner=? WHERE id=?',(json.dumps([platform.node(),999999]),key))
        return key

    def test_dead_owner_exhausted_budget_settles_without_waiting(self):
        self.study.budget(dict(maxNew=1,maxWorkers=1))
        a=step('first',.82)
        key=self.orphan(a)
        with patch.dict(Study.workflow.__globals__,_live=lambda pid:False):
            result=self.flow(a)
        self.assertEqual(result['state'],'paused')
        self.assertFalse(self.study.budget()['leases'])
        self.assertEqual(self.study.budget()['coreSeconds'],self.study.timeout)
        self.assertEqual(self.study.get(key)['interruptions'],1)
        self.assertEqual(self.study.get(key)['status'],'pending')
        self.assertFalse(self.calls)
        history=[e['text'] for e in self.study.events() if e['category']=='interrupted-worker']
        self.assertEqual(history[0]['id'],key)
        self.assertEqual(history[0]['reservedCoreSecondsCharged'],self.study.timeout)

    def test_orphan_does_not_block_an_unrelated_job(self):
        self.study.budget(dict(maxRetries=0,maxNew=3,maxWorkers=1))
        key=self.orphan(step('first',.82))
        with patch.dict(Study.workflow.__globals__,_live=lambda pid:False):
            self.assertEqual(self.study.run(step('other',.9)['input'])['status'],'complete')
            self.study.resume([key])
        self.assertEqual(self.study.get(key)['status'],'pending')
        self.assertEqual(self.calls,[.9])
        self.assertFalse(self.study.budget()['leases'])

    def test_orphan_restart_costs_retry_and_new_job(self):
        self.study.budget(dict(maxRetries=1,maxNew=2,maxWorkers=1))
        a=step('first',.82)
        key=self.orphan(a)
        with patch.dict(Study.workflow.__globals__,_live=lambda pid:False):
            self.assertEqual(self.flow(a)['state'],'complete')
        self.assertEqual(self.study.get(key)['status'],'complete')
        budget=self.study.budget()
        self.assertEqual((budget['starts'],budget['retries']),(2,1))
        self.assertFalse(budget['leases'])
        self.assertEqual(self.calls,[.82])


if __name__=='__main__':unittest.main()
