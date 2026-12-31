"""Isolation, recovery, and numerical equivalence of serial Study workers."""
import importlib.util
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

BRIDGE=Path(__file__).resolve().parents[1]/'bridge'
api=runpy.run_path(str(BRIDGE/'study_api.py'))
mcp=runpy.run_path(str(BRIDGE/'study_mcp.py'))
Study=api['Study']
Worker=api['_SeriesWorker']
spec=dict(kind='pyscf',method='rhf',basis='sto-3g',cores=1,memoryMB=512,
          atoms=[dict(el='H',x=0,y=0,z=z) for z in [0.,.74]])


class WorkerProtocol(unittest.TestCase):
    def setUp(self):
        self.workspace=tempfile.TemporaryDirectory()
        self.addCleanup(self.workspace.cleanup)
        self.w=Worker()
        self.addCleanup(self.w.close)

    def test_eligibility(self):
        key=api['_series_key']
        self.assertEqual(key(spec),(1,512))
        for extra in [dict(kind='isolatedSkill'),dict(kind='psi4'),dict(kind='periodicNEO'),
                      dict(engine='orca'),dict(method='custom-xc'),dict(pyscf=dict(device='auto')),
                      dict(pyscf=dict(customBases={'data':True})),dict(pyscf=dict(ecpMap={'H':'x'}))]:
            self.assertIsNone(key(dict(spec,**extra)))
        with patch.dict(Worker.run.__globals__,_worker=lambda q,t:q['kind']):
            self.assertEqual(self.w.run(dict(spec,kind='isolatedSkill'),6,{}),'isolatedSkill')
        self.assertIsNone(self.w.proc)

    def test_reject_parallel_reuse_and_non_boolean(self):
        s=Study('guards',self.workspace.name)
        with self.assertRaises(ValueError):
            s.sweep(spec,axes={'basis':['sto-3g']},workers=2,reuse_worker=True)
        self.assertEqual(list(s.monitor()),[])
        ids=s.plan([spec]).ids
        with self.assertRaises(ValueError):s.resume(ids,workers=2,reuse_worker=True)
        with self.assertRaises(ValueError):s.resume(ids,reuse_worker=1)
        self.assertEqual(s.get(ids[0])['status'],'pending')
        self.assertEqual(s.resume(ids,max_new=0,reuse_worker=True).records[0]['status'],'pending')

    def test_timeout_shutdown_wrong_index_and_resource_switch(self):
        start=subprocess.Popen
        def fake(code):
            def launch(cmd,**kwargs):
                self.assertEqual(cmd[-1],'--series-worker')
                return start([sys.executable,'-I','-B','-u','-c',code],**kwargs)
            return patch.object(subprocess,'Popen',side_effect=launch)
        with fake('import sys,time;sys.stdin.readline();time.sleep(60)'):
            t=time.monotonic()
            with self.assertRaises(TimeoutError):
                self.w.run(spec,1,{})
            self.assertLess(time.monotonic()-t,15)
            self.assertIsNone(self.w.proc)
        with fake('import sys;sys.stdin.readline();print(\'{"index":7,"result":1,"retire":false}\')'):
            with self.assertRaisesRegex(RuntimeError,'Unexpected'):
                self.w.run(spec,20,{})
        self.assertIsNone(self.w.proc)
        message='import sys,json\nfor i,line in enumerate(sys.stdin,1):print(json.dumps(dict(index=i,result=i,retire=False)))'
        with fake(message) as launch:
            for m,i in [(512,1),(512,2),(768,1)]:
                self.assertEqual(self.w.run(dict(spec,memoryMB=m),20,{}),i)
            self.assertEqual(launch.call_count,2)
            self.w.close()
            self.assertFalse(Path(self.w.scratch.name).exists())

    def test_retire_and_crash(self):
        start=subprocess.Popen
        def launch(cmd,**kwargs):
            return start([sys.executable,'-I','-B','-c',
                'import sys;sys.stdin.readline();print(\'{"index":1,"result":42,"retire":true}\')'],**kwargs)
        with patch.object(subprocess,'Popen',side_effect=launch):
            self.assertEqual(self.w.run(spec,20,{}),42)
            self.assertIsNone(self.w.proc)
        def crash(cmd,**kwargs):
            return start([sys.executable,'-I','-B','-c','import sys;sys.stdin.readline();sys.exit(3)'],**kwargs)
        with patch.object(subprocess,'Popen',side_effect=crash):
            with self.assertRaisesRegex(RuntimeError,'exited'):self.w.run(spec,20,{})
        self.assertIsNone(self.w.proc)


@unittest.skipUnless(importlib.util.find_spec('pyscf'),'Optional PySCF not available')
class SeriesStudy(unittest.TestCase):
    def setUp(self):
        self.workspace=tempfile.TemporaryDirectory()
        self.addCleanup(self.workspace.cleanup)
        self.root=Path(self.workspace.name)

    def test_real_mcp_cap_and_reopen(self):
        cfg=SimpleNamespace(timeout=90,root=self.root,max_workers=1,max_cores=1,max_memory_mb=512)
        call=mcp['call']
        args=dict(study='series',spec=spec,axes={'basis':['sto-3g','3-21g','6-31g']},reuseWorker=True)
        planned=call('aether_sweep',dict(**args,maxNew=0),cfg)
        self.assertEqual([r['status'] for r in planned],['pending']*3)
        done=call('aether_resume',dict(study='series',maxNew=2,reuseWorker=True),cfg)
        self.assertEqual([r['status'] for r in done],['complete','complete','pending'])
        study=Study('series',self.root)
        records=study.resume([r['id'] for r in done],reuse_worker=True).records
        self.assertEqual([r['workerPoint'] for r in records],[1,2,1])
        self.assertEqual(records[0]['digest'],done[0]['digest'])
        self.assertAlmostEqual(records[0]['result']['energy'],-1.1167593074,places=8)
        self.assertEqual(records[0]['reservation']['cores'],1)
        self.assertEqual(call('aether_resume',dict(study='series',reuseWorker=True),cfg),[])

    def test_failure_discards_process_and_respects_attempts(self):
        s=Study('retry',self.root)
        todo=s.plan([spec,dict(spec,multiplicity=2),dict(spec,method='mp2'),spec],force=True)
        records=s.resume(todo.ids,reuse_worker=True).records
        self.assertEqual([r['status'] for r in records],['complete','failed','complete','complete'])
        self.assertEqual([r['workerPoint'] for r in records],[1,2,1,2])
        first,last=records[0]['result'],records[-1]['result']
        for r in (first,last):
            for stage in r['execution']['stages']:stage.pop('seconds',None)
        self.assertEqual(first,last)
        self.assertLess(records[2]['result']['energy'],first['energy'])


if __name__=='__main__':unittest.main()
