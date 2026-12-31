"""A Study replay reruns the engine and fails on out-of-budget metric differences."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import runpy
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
Study=runpy.run_path(str(ROOT/'bridge/study_api.py'))['Study']
H2=dict(kind='pyscf',method='rhf',basis='sto-3g',cores=1,memoryMB=512,
        atoms=[dict(el='H',x=0.,y=0.,z=z) for z in (0.,.74)])


class Replay(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.study=Study('replay limits',folder.name)

    def execute(self,result):
        # Use the tested bridge build even before installing a wheel.
        log=StringIO()
        with patch.dict(sys.modules,{'aether_research':SimpleNamespace(Study=Study)}),redirect_stdout(log):
            runpy.run_path(str(Path(result['directory'])/'reproduce.py'),run_name='__main__')
        return log.getvalue()

    def test_real_h2(self):
        r=self.study.run(H2)
        self.assertEqual(r['status'],'complete',r.get('error'))
        self.assertAlmostEqual(r['metrics']['energyHa'],-1.1167593073964,places=9)
        limits={'energyHa':1.e-9,'spinSquare':1.e-10}
        result=self.study.export(replay_tolerances=limits)
        policy=json.loads(Path(result['manifest']).read_bytes())['studyReplay']
        self.assertEqual(policy['absoluteTolerances'],limits)
        self.assertIn('exceeded absolute tolerances {}',self.execute(result))
        self.assertTrue(self.study.audit()['ok'])

    def test_threshold_failure_missing_and_wrong_units(self):
        values=dict(energyHa=-1.,spinSquare=0.,converged=True)
        with patch.dict(Study._run_claim.__globals__,_worker=lambda *_:values.copy()):
            self.study.run(H2)
            result=self.study.export(replay_tolerances={'energyHa':1/128,'spinSquare':0})
            values['energyHa']=-1.+1/128
            self.execute(result) # inclusive threshold
            values['energyHa']=-1.+1/64
            with self.assertRaisesRegex(SystemExit,'Replay failed'):self.execute(result)
            values.update(energyHa=-1.,spinSquare=1e-7)
            with self.assertRaisesRegex(SystemExit,'Replay failed'):self.execute(result)
            del values['spinSquare']
            with self.assertRaisesRegex(SystemExit,'Replay failed'):self.execute(result)
            values.update(spinSquare=0.,energyUnit='eV')
            with self.assertRaisesRegex(SystemExit,'Replay failed'):self.execute(result)

    def test_limits_rejected_before_export(self):
        with patch.dict(Study._run_claim.__globals__,_worker=lambda *_:dict(energyHa=-1.,converged=True)):
            self.study.run(H2)
        for invalid in ({},{'gapEV':1.},{'energyHa':False},{'energyHa':-1.},
                        {'energyHa':float('nan')},{'energyHa':float('inf')},'wrong'):
            with self.assertRaises(ValueError):
                self.study.export(replay_tolerances=invalid)
        self.assertFalse((self.study.path/'publication').exists())

    def test_unchanged_compatibility_and_tamper(self):
        with patch.dict(Study._run_claim.__globals__,_worker=lambda *_:dict(energyHa=-1.,converged=True)):
            self.study.run(H2)
            result=self.study.export()
            self.assertIn('descriptive only',self.execute(result))
        folder=Path(result['directory'])
        (folder/'inputs/R0001.json').write_text('{}')
        with self.assertRaisesRegex(SystemExit,'Changed input'):self.execute(result)
        Path(result['manifest']).write_text('{}')
        with self.assertRaisesRegex(SystemExit,'Changed replay manifest'):self.execute(result)

    def test_no_completed_jobs_fails(self):
        self.study.plan([H2])
        result=self.study.export()
        with self.assertRaisesRegex(SystemExit,'No completed calculation'):self.execute(result)


if __name__=='__main__':unittest.main()
