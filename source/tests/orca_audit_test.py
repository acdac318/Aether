import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from orca_audit import inspect_one


class Audit(unittest.TestCase):
    def test_lossless_and_independent_summary_does_not_stage_or_execute(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'candidate.inp'
            src='! RHF STO-3G EnGrad\n* xyz 0 1\nH 0 0 0\nH 0 0 .74\n*\n'
            p.write_bytes(src.encode('ascii'))
            r=inspect_one(p,crosscheck=True)
            self.assertTrue(r['lossless'] and r['independentRHFAllowed'])
            self.assertEqual(2,r['independentBasis']['nao'])
            self.assertFalse(r['executed'] or r['productionApproved'])
            self.assertEqual(list(p.parent.iterdir()),[p])
            self.assertNotIn('candidate',json.dumps(r))
            self.assertNotIn('H 0 0',json.dumps(r))
            self.assertEqual(p.read_bytes(),src.encode('ascii'))
            p.with_suffix('.out').write_bytes(b'ORCA TERMINATED NORMALLY\n')
            bad=inspect_one(p)
            self.assertEqual(bad['existingOutput']['verified'],False)
            self.assertIn('input-echo',bad['existingOutput']['rejected'])
            self.assertIn('scf',bad['existingOutput']['rejected'])

    def test_unsupported_is_rejected_before_review(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'bad.inp'
            p.write_text('! RHF STO-3G\n* xyzfile 0 1 remote.xyz\n',encoding='ascii')
            with self.assertRaises(ValueError):
                inspect_one(p)


if __name__=='__main__':
    unittest.main()
