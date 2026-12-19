"""Verify large Study results across SQLite, restart, export and audit.

Set AETHER_TEST_ICE_RESULT to an existing periodic NEO JSON for the optional
storage measurement. All writes are made to disposable test ledgers.
"""
import json
import os
from pathlib import Path
import runpy
import tempfile
import unittest
from unittest.mock import patch


ROOT=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(ROOT/'bridge/study_api.py'))
Study=api['Study']
encode=api['encode']
sample=dict(kind='pyscf',method='rhf',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0.,.74)])
large=dict(energyHa=-1.125,converged=True,values=[-0.,1.2345678901234567,1.e-300]*4000)


class StudyStorage(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.s=Study('Storage',temp.name,timeout=7200)
        self.root=Path(temp.name)

    def store(self,result,job=sample,legacy=False):
        attrs={'_worker':lambda q,t:result}
        if legacy:attrs['_pack_job']=lambda x:x
        with patch.dict(Study._run_claim.__globals__,attrs):
            return self.s.run(job,force=True)

    def payload(self,k):
        with self.s.db() as c:
            return c.execute('SELECT data FROM jobs WHERE id=?',(k,)).fetchone()[0]

    def test_mixed_ledger(self):
        old=self.store(large,legacy=True)
        new=self.store(large)
        bad=self.store(dict(large,converged=False))
        small=self.store(dict(energyHa=-1.))
        self.assertIsInstance(self.payload(old['id']),str)
        self.assertIsInstance(self.payload(new['id']),bytes)
        self.assertIsInstance(self.payload(small['id']),str)
        self.assertEqual(new['digest'],old['digest'])
        self.assertEqual(bad['status'],'excluded')
        self.assertIsInstance(self.payload(bad['id']),bytes)
        bundle=Path(self.s.export()['directory'])
        self.assertEqual(self.s.compact()['recordsCompressed'],1)
        self.assertEqual(self.s.compact()['recordsCompressed'],0)
        reopened=Study('Storage',self.root)
        self.assertEqual(encode(list(reopened.monitor(detail=True))),encode([old,new,bad,small]))
        self.assertTrue(reopened.audit()['ok'])
        self.assertEqual(encode(json.loads((bundle/'outputs/R0002.json').read_bytes())),encode(large))

    def test_invalid_payload(self):
        job=self.store(large)
        k=job['id']
        data=self.payload(k)
        changed={**job,'metrics':dict(energyHa=-2.)}
        for damaged in (data[:-1],data+b'junk',api['_pack_job'](encode(changed))):
            with self.s.db() as c:c.execute('UPDATE jobs SET data=? WHERE id=?',(damaged,k))
            with self.assertRaises(ValueError):self.s.get(k)

    def test_atomic_upgrade(self):
        first=self.store(large,legacy=True)
        second=self.store(large,legacy=True)
        second['digest']='changed'
        with self.s.db() as c:
            c.execute('UPDATE jobs SET data=? WHERE id=?',(encode(second),second['id']))
        with self.assertRaises(ValueError):self.s.compact()
        self.assertIsInstance(self.payload(first['id']),str)
        self.s._claim(self.s.plan([sample],force=True).ids[0])
        with self.assertRaisesRegex(ValueError,'running'):self.s.compact()

    @unittest.skipUnless(os.environ.get('AETHER_TEST_ICE_RESULT'),'optional saved Ice Ic result')
    def test_saved_ice(self):
        obj=json.loads(Path(os.environ['AETHER_TEST_ICE_RESULT']).read_bytes())
        result=obj.get('result',obj)
        job=obj['job'] if 'job' in obj else result['settings']
        row=self.store(result,job,legacy=True)
        self.assertEqual(row['status'],'complete')
        k=row['id']
        raw=len(self.payload(k).encode())
        stats=self.s.compact()
        packed=len(self.payload(k))
        self.assertLess(packed,raw)
        self.assertEqual(encode(Study('Storage',self.root).get(k)),encode(row))
        out=Path(self.s.export()['directory'])/'outputs/R0001.json'
        self.assertEqual(encode(json.loads(out.read_bytes())),encode(result))
        self.assertTrue(self.s.audit()['ok'])
        print(json.dumps(dict(**stats,raw=raw,packed=packed,digest=row['digest'])))


if __name__=='__main__':unittest.main()
