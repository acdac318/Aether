"""Projected secants and persistent adaptive queue workers."""
import json
from pathlib import Path
import sys
import unittest
import tempfile
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bridge"))
import adaptive as a
import relax as r


class AdaptiveMethods(unittest.TestCase):
    def test_tangent_and_backtracking(self):
        x=np.array([[0.,0,0],[1.,0,0],[0,1.,0]])
        p=dict(coordinate=[0,1],frozen=[0])
        u=r.normal(x,p)[1]
        g=np.zeros_like(x)
        g[1,1]=.01
        old=x.copy()
        old[1,1]=-.001
        old[1,0]=.95
        prior=dict(tangent=.5*g,secants=[(g,-g)]*6)
        seq=r._update_history(x,g,u,old,prior)
        self.assertEqual(len(seq),1)
        for row in seq[0]:
            self.assertEqual(np.sum(u*row),0.)
        dx=r._trial_step(g,dict(trust=.04,rejected=0),seq)
        self.assertLess(np.sum(g*dx),0.)
        np.testing.assert_array_equal(dx[0],0.)
        self.assertAlmostEqual(dx[1,1],-.002)
        np.testing.assert_array_equal(r._trial_step(g,dict(trust=.02,rejected=1),seq),dx/2)
        self.assertLessEqual(np.linalg.norm(r._trial_step(g*100,dict(trust=.02,rejected=0),seq),axis=1).max(),.0200000000001)
        self.assertEqual(r._update_history(x,g,u,None,None),[])

    def test_rejected_trial_keeps_previous_secants(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            old=dict(steps=1,trust=.04,energy=-2.,q=.8,folder="first",files={"result.json":"old"},rejected=0)
            result=dict(gradient=.1,energy=-1.9,overlap=1.,converged=True,q=.8)
            ok,_=a.evaluate(old,result,dict(minOverlap=.8),folder)
            self.assertFalse(ok)
            self.assertEqual(old["files"],{"result.json":"old"})
            self.assertEqual(old["folder"],"first")
            self.assertEqual(old["rejected"],1)

    def test_session_reuse_restart_and_shutdown(self):
        import io
        from unittest.mock import MagicMock
        def child():
            p=MagicMock()
            p.poll.return_value=None
            p.stdin=io.BytesIO()
            p.stdout=io.BytesIO(b"a\nb\nc\n")
            return p
        first,second,failed=child(),child(),child()
        failed.stdout=io.BytesIO()
        with tempfile.TemporaryDirectory() as tmp, patch.object(a.subprocess,"Popen",side_effect=[first,second,failed]) as spawn:
            def run(pool,name,cpu):
                folder=Path(tmp)/name
                folder.mkdir()
                (folder/"result.json").write_text(json.dumps(dict(cpus=[cpu])))
                pool(dict(plan=dict(engine="pyscf"),cpus=[cpu]),folder)
            second.stdout=io.BytesIO(b"c\n")
            with a._Workers(a.worker) as pool:
                run(pool,"a",0)
                run(pool,"b",0)
                self.assertEqual(spawn.call_count,1)
                run(pool,"c",2)
                first.wait.assert_called_once()
                self.assertEqual(spawn.call_count,2)
                with self.assertRaisesRegex(RuntimeError,"worker.log"):
                    run(pool,"d",0)
                failed.wait.assert_called_once()
            second.wait.assert_called_once()

    def test_single_use_plans(self):
        with patch.object(a,"worker",return_value="single") as run:
            with a._Workers(run) as pool:
                for plan in (dict(engine="pyscf",reuseWorker=False),dict(engine="orca")):
                    self.assertEqual(pool(dict(plan=plan),None),"single")
            self.assertEqual(run.call_count,2)


if __name__=="__main__":
    unittest.main()
