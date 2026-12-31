"""Read-side ledger regressions. All data is synthetic and temporary."""
from pathlib import Path
import runpy
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

bridge=Path(__file__).resolve().parents[1]/'bridge'
api=runpy.run_path(str(bridge/'study_api.py'))
mcp=runpy.run_path(str(bridge/'study_mcp.py'))
Study=api['Study']
encode=api['encode']


def request(i):
    return dict(kind='pyscf',method='rhf',basis='sto-3g',
                atoms=[dict(el='H',x=0.,y=0.,z=z) for z in (0.,.7+i*.01)])


class StudyLookup(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=folder.name
        self.env=dict(python='mock',code='development')
        self.vars=Study.__init__.__globals__
        for study in (Study,mcp['Study']):
            ctx=patch.dict(study.__init__.__globals__,versions=lambda:self.env.copy())
            ctx.start()
            self.addCleanup(ctx.stop)
        self.s=Study('lookup',self.root)

    def item(self,i,wall=1.,large=False):
        out=dict(energyHa=-1.-i*.01,converged=True)
        if large:out['padding']='x'*30000
        with patch.dict(self.vars,_worker=lambda q,t:out):
            row=self.s.run(request(i),force=True)
        self.assertEqual(row['status'],'complete',row['error'])
        row['wallSeconds']=wall
        with self.s.db() as c:
            c.execute('UPDATE jobs SET data=? WHERE id=?',(api['_pack_job'](encode(row)),row['id']))
        return row

    def test_exact_index_duplicate_and_changed_environment(self):
        sample=request(0)
        for v in (5.,2.,3.,14.):self.item(0,v,large=v==2.)
        self.item(1)
        with patch.dict(self.vars,_unpack_job=unittest.mock.Mock(wraps=api['_unpack_job'])):
            result=self.s.estimate(x for x in [sample,request(4),sample])
            self.assertEqual(self.vars['_unpack_job'].call_count,4)
            self.assertEqual([x['wallSeconds'] for x in result],[4.,None,4.])
        self.item(0,8.)
        self.assertEqual(self.s.estimate([sample])[0]['wallSeconds'],5.)
        self.env['code']='different'
        self.assertIsNone(Study('lookup',self.root).estimate([sample])[0]['wallSeconds'])
        with self.s.db() as c:
            query='EXPLAIN QUERY PLAN SELECT id,hash,status,data FROM jobs WHERE hash=? AND status=? ORDER BY rowid DESC'
            self.assertIn('lookup',' '.join(r[-1] for r in c.execute(query,('key','complete'))))

    def test_page_and_mcp_only_verify_requested_rows(self):
        rows=[self.item(i,large=i==1) for i in range(5)]
        page=list(self.s.monitor())[1:3]
        self.assertEqual(self.s.monitor_page(1,2,detail=True),dict(total=5,jobs=rows[1:3]))
        self.assertEqual(self.s.monitor_page(5,10),dict(total=5,jobs=[]))
        for off,limit in ((True,1),(0,False),(0,0),(-1,1),(0,2**63)):
            with self.assertRaises(ValueError):self.s.monitor_page(off,limit)
        env=mcp['Study'].__init__.__globals__
        with patch.dict(env,_unpack_job=unittest.mock.Mock(wraps=env['_unpack_job'])):
            result=mcp['call']('aether_monitor',dict(study='lookup',offset=1,limit=2),
                               SimpleNamespace(root=self.root,timeout=90))
            self.assertEqual(result['jobs'],page)
            self.assertEqual(result['total'],5)
            self.assertEqual(env['_unpack_job'].call_count,2)
        self.assertNotIn('result',page[0])

    def test_offset_over_nonzero_and_sparse_rowids(self):
        rows=self.s.plan([request(i) for i in range(7)]).records
        with self.s.db() as c:
            c.execute('UPDATE jobs SET rowid=rowid+100')
        self.assertEqual(self.s.monitor_page(1,2,detail=True)['jobs'],rows[1:3])
        with self.s.db() as c:
            c.execute('UPDATE jobs SET rowid=rowid+20 WHERE rowid>101')
        self.assertEqual(self.s.monitor_page(2,3,detail=True)['jobs'],rows[2:5])
        self.assertEqual(self.s.monitor_page(6,3,detail=True)['jobs'],rows[6:])

    def test_result_order_and_resume_migration(self):
        old=self.item(0,large=True)
        ids=self.s.plan([request(2),request(1),request(3)]).ids
        self.s._claim(ids[0])
        with self.s.db() as c:c.execute('DROP INDEX unfinished')
        reopened=Study('lookup',self.root)
        with reopened.db() as c:
            self.assertIn('unfinished',{r[1] for r in c.execute('PRAGMA index_list(jobs)')})
        self.assertEqual(reopened.get(old['id']),old)
        with patch.dict(self.vars,_unpack_job=unittest.mock.Mock(wraps=api['_unpack_job'])):
            self.assertEqual(reopened.resume(max_new=0).ids,ids)
            self.assertEqual(self.vars['_unpack_job'].call_count,3)
        order=[ids[2],old['id'],ids[0]]
        self.assertEqual([row['id'] for row in api['Results'](reopened,order).records],order)
        with self.assertRaises(KeyError):list(reopened._records(['missing']))

    def test_integrity_in_page_estimate_resume_and_full_scan(self):
        a=self.item(0)
        self.item(1)
        a['metrics']={'energyHa':9999.}
        with self.s.db() as c:c.execute('UPDATE jobs SET data=? WHERE id=?',(encode(a),a['id']))
        with self.assertRaises(ValueError):self.s.estimate([request(0)])
        with self.assertRaises(ValueError):self.s.monitor_page(0,1)
        with self.assertRaises(ValueError):list(self.s.monitor(detail=True))
        self.assertEqual(len(self.s.monitor_page(1,1)['jobs']),1)
        job=self.s.plan([request(3)]).ids[0]
        with self.s.db() as c:c.execute('UPDATE jobs SET hash=? WHERE id=?',('invalid',job))
        with self.assertRaises(ValueError):self.s.resume(max_new=0)


if __name__=='__main__':unittest.main()
