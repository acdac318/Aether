"""Verified ledger forecasts must not become measured calculation timings."""
from pathlib import Path
import runpy
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

bridge=Path(__file__).resolve().parents[1]/'bridge'
api=runpy.run_path(str(bridge/'study_api.py'))
mcp=runpy.run_path(str(bridge/'study_mcp.py'))


def q(i):
    return dict(kind='pyscf',basis='sto-3g',method='rhf',atoms=[
        dict(el='H',x=0.,y=0.,z=z) for z in (0.,.70+.001*i)])


class Forecast(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=tmp.name
        self.env=dict(code='forecast-test')
        for cls in (api['Study'],mcp['Study']):
            ctx=patch.dict(cls.__init__.__globals__,versions=lambda:self.env.copy())
            ctx.start()
            self.addCleanup(ctx.stop)
        self.s=api['Study']('forecast',self.root,timeout=120)
        self.vars=self.s.estimate.__globals__

    def add(self,n,dt,fail=False,**kwargs):
        def local(*args):
            if fail:raise TimeoutError('deadline')
            return dict(energyHa=-1.,converged=True)
        with patch.dict(self.vars,_worker=local):
            row=self.s.run(q(n),force=True)
        self.assertEqual(row['status'],'failed' if fail else 'complete',row['error'])
        row.update(wallSeconds=dt,timing=dict(peakMiB=100+n),**kwargs)
        with self.s.db() as c:
            c.execute('UPDATE jobs SET data=? WHERE id=?',(api['encode'](row),row['id']))
        return row['id']

    def predict(self,request):
        return self.s.estimate([request],forecast=True)[0]['forecast']

    def test_forecast_separate_and_bounded(self):
        for i in range(4):self.add(i,i+1.)
        self.add(7,90.,workerPoint=2)
        self.assertNotIn('forecast',self.s.estimate([q(5)])[0])
        plain=self.s.estimate([q(5),q(1)],forecast=True)
        self.assertIsNone(plain[0]['wallSeconds'])
        self.assertEqual(plain[1]['wallSeconds'],2.)
        f=plain[0]['forecast']
        self.assertEqual((f['neighbors'],f['medianSeconds'],f['p90Seconds'],f['p90PeakMiB']),(4,2.,4.,103))
        self.assertEqual(self.predict(dict(q(5),basis='6-31g'))['neighbors'],0)
        self.assertEqual(self.predict(dict(q(5),pyscf=dict(convTol=1e-11)))['neighbors'],0)
        self.assertEqual(self.predict(dict(q(5),cores=2))['neighbors'],0)
        self.assertEqual(self.predict(dict(q(5),multiplicity=2))['confidence'],'unavailable')
        self.assertEqual(self.predict(dict(kind='PCET'))['confidence'],'unavailable')
        self.assertEqual(self.s.estimate([],forecast=True),[])
        with self.assertRaises(ValueError):self.s.estimate([q(0)],forecast='false')
        self.env['code']='new'
        self.s=api['Study']('forecast',self.root)
        self.assertEqual(self.predict(q(5))['neighbors'],0)

    def test_mcp_deadlines_and_failed_attempts(self):
        for i in range(3):self.add(i,i+1.)
        self.add(3,60.,True)
        f=mcp['call']('aether_estimate',dict(study='forecast',requests=[q(9)],forecast=True),
                      SimpleNamespace(root=self.root,timeout=120))[0]['forecast']
        self.assertEqual((f['neighbors'],f['medianSeconds'],f['observedSuccessRate']),(4,2.,.75))
        self.assertEqual((f['failuresOrExclusions'],f['budgetOrTimeout']),(1,1))
        self.assertIsNone(f['p90Seconds'])
        short=self.predict(dict(q(9),maxSeconds=1))
        self.assertEqual(short['observedSuccessRate'],.25)
        self.assertIsNone(short['medianSeconds'])

    def test_limit_and_integrity(self):
        self.add(0,1.)
        self.assertIsNone(self.predict(q(1))['medianSeconds'])
        self.s.plan([q(i) for i in range(1,130)])
        self.assertEqual(self.predict(q(133))['neighbors'],0)
        self.add(150,1.)
        k=self.add(151,1.)
        row=self.s.get(k)
        row['metrics']['energyHa']=0.
        with self.s.db() as c:
            c.execute('UPDATE jobs SET data=? WHERE id=?',(api['encode'](row),k))
        with self.assertRaises(ValueError):self.predict(q(152))


if __name__=='__main__':unittest.main()
