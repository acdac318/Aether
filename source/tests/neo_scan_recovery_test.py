"""NEO-HF scan scheduling, isolated worker failure and strict energy checks."""
from pathlib import Path
import json
import os
import subprocess
import sys
import unittest
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
if (root/'python/src/aether_research').is_dir():
    sys.path.insert(0,str(root/'python/src'))
from aether_research import isotope_pcet as api

frames = [[dict(el="H",x=x,y=0,z=.58),dict(el="O",x=0,y=0,z=0),
           dict(el="H",x=-.76,y=0,z=.58)] for x in (.74,.76,.78,.80)]
settings = dict(sites=[1],basis="cc-pvdz",workers=2,cores=1,energy_only=True)


class ScanRecoveryTest(unittest.TestCase):
    def test_auto_and_private_match_strictly(self):
        shared = api.neo_scan(frames, **settings)
        private = api.neo_scan(frames, share_fixed=False, start_method='spawn', **settings)
        self.assertTrue(shared["sharedFixed"], shared['shareReason'])
        self.assertFalse(private["sharedFixed"])
        self.assertIsNone(shared["recovery"])
        self.assertEqual([p['index'] for p in shared['points']],list(range(4)))
        for a,b in zip(shared['points'], private['points']):
            for isotope in 'HD':
                value = a['neo'][isotope]
                self.assertTrue(value['converged'])
                self.assertEqual(value['acceptance'],'state')
                self.assertLess(value['jointResidual'],1e-8)
                self.assertLess(value['deltaDensity'],1e-8)
                self.assertLess(value['verificationDeltaHa'],1e-11)
                self.assertAlmostEqual(value['energyHa'],b['neo'][isotope]['energyHa'],delta=2e-11)
            self.assertAlmostEqual(a['neo']['deltaEnergyHa'],b['neo']['deltaEnergyHa'],delta=2e-11)

    def test_single_frame_chunks_do_not_change_predictors(self):
        with patch.object(api,'_shared_arrays',side_effect=AssertionError()):
            result=api.neo_scan(frames[:2], **settings)
        self.assertFalse(result['sharedFixed'])
        self.assertTrue(all('integrals' not in row for row in result['points']))

    def test_no_memory_uses_private_integrals(self):
        with patch.object(api,'_share_capacity',return_value=False):
            result=api.neo_scan(frames, **settings)
        self.assertFalse(result['sharedFixed'])
        self.assertIn("memory",result['shareReason'])
        self.assertIsNone(result['recovery'])
        self.assertTrue(all(row['neo']['D']['acceptance']=='state' for row in result['points']))

    def test_failed_worker_is_retried_once_in_isolation(self):
        # A real child exits before returning a result. No production fault hook.
        base=dict(settings,charge=0,neo=True,optimize=False,harmonic=False,integral_reuse=True,
                  energy_options={},maxSeconds=120,memoryMB=1024,maxCycle=100)
        chunk=(range(2),base,frames[:2],True)
        real_run=subprocess.run
        calls=[]
        def exit_first(args,**kwargs):
            calls.append(kwargs['env'].get('AETHER_RUST'))
            if len(calls)==1:
                args=[sys.executable,'-I','-c',
                      'import os,sys; print("neo-stage frame 0",file=sys.stderr,flush=True); os._exit(71)']
            return real_run(args,**kwargs)
        with patch.object(subprocess,'run',side_effect=exit_first):
            rows,retry=api._windows_scan([chunk])
        self.assertEqual(retry['exitCodes'],[71])
        self.assertEqual(retry['stages'],['frame 0'])
        self.assertEqual(len(calls),2)
        self.assertEqual(calls[-1],'off')
        exact=api._scan_chunk(chunk)
        for r,ref in zip(rows,exact):
            for k in 'HD':
                self.assertEqual(r['neo'][k]['acceptance'],'state')
                self.assertAlmostEqual(r['neo'][k]['energyHa'],ref['neo'][k]['energyHa'],delta=2e-11)

    def test_repeated_exit_and_solver_errors_propagate(self):
        chunk=(range(2),settings,frames[:2],True)
        with patch.object(api,'_win_chunk',side_effect=api._ScanExit(9,'preparation')) as f:
            with self.assertRaisesRegex(RuntimeError,'retry failed'):
                api._windows_scan([chunk])
            self.assertEqual(f.call_count,2)
        with patch.object(api,'_win_chunk',side_effect=ValueError('SCF rejected')) as f:
            with self.assertRaisesRegex(ValueError,'SCF rejected'):
                api._windows_scan([chunk])
            self.assertEqual(f.call_count,1)

    @unittest.skipUnless(sys.platform=="win32",'Windows spawn bootstrap')
    def test_spawn_from_stdin(self):
        # multiprocessing.spawn on rc2 opens a nonexistent path ending in <stdin>.
        code = ("import sys; sys.path.insert(0,sys.argv[1]); "
                "from aether_research import neo_scan; "
                f"print(neo_scan({frames!r},**{settings!r})['recovery'])")
        done = subprocess.run([sys.executable,'-I','-B','-',str(Path(api.__file__).resolve().parents[1])],
                              input=code,text=True,capture_output=True,timeout=150)
        self.assertEqual(done.returncode,0,done.stderr[-1000:])
        self.assertEqual(done.stdout.strip(),'None')


if __name__=='__main__':
    unittest.main()
