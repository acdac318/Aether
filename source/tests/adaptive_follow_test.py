"""Explicit surface chains must not turn previous energies into new results."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here/'rot' if (here/'rot/relax.py').is_file() else here.parent/'bridge'))
import adaptive as aq
import relax


def plan(**options):
    p = dict(format=aq.FORMAT, engine="pyscf", method="HF", basis="sto-3g",
             atoms=[["O",0.,0.,0.],["H",1.,0.,0.],["H",-.25,.95,0.]], charge=0, multiplicity=1,
             targets=[1.,1.02,1.04,1.06], coordinate=[0,1], frozen=[0], trust=.06,
             gradient=1.e-5, maxSteps=20, minOverlap=.9, followSurface=True,
             cpus=1, slots=1, widths=[1], times={"1":[1.]}, policy="fixed",
             memoryMiB=2048, workerMiB=768)
    p.update(options)
    return aq.validate(p)


class FollowSurface(unittest.TestCase):
    def test_eligibility(self):
        for change in (dict(followSurface=1),dict(engine="orca"),dict(multiplicity=2),
                       dict(method="PBE0"),dict(mirror=True),dict(coordinate=[0,1,2]),
                       dict(charges=[[1.,0.,0.,4.]])):
            with self.assertRaises(ValueError):
                plan(**change)
        self.assertEqual(aq._chains(plan(followSurface=False),range(4)), {})
        self.assertEqual(aq._chains(plan(slots=3,cpus=3),range(4)), {1:0,3:2})
        p=plan(targets=[1.,1.02,1.01,1.05,1.2])
        pts=aq.initial(p)["points"]
        for x in pts:
            x.update(status="converged",folder="",files={})
        links=aq._chains(p,pts)
        self.assertEqual([len(aq._neighbours(p,pts,links,i)) for i in range(5)],[0,1,1,1,0])

    def test_resume_and_hold(self):
        p=plan()
        state=aq.initial(p)
        seen=[]
        def worker(task,folder):
            i=task["lane"]["index"]
            sources=task.get("sources",[])
            seen.append((i,[s["index"] for s in sources]))
            result=dict(energy=-10.+i,converged=True,gradient=0.,q=p["targets"][i],
                        overlap=.2 if i==1 else 1.,files=["result.json"])
            if sources:
                result["surfaceSeed"]=dict(indices=seen[-1][1])
            aq.atomic(folder/"result.json",result)
            return result
        with tempfile.TemporaryDirectory() as temp, contextlib.redirect_stdout(io.StringIO()):
            root=Path(temp)
            aq.schedule(p,[0],root,state,run=worker)
            self.assertEqual(seen,[(0,[]),(1,[0]),(2,[]),(3,[2])])
            self.assertEqual(state["points"][1]["status"],"hold")
            self.assertEqual(state["points"][1]["steps"],0)
            self.assertNotIn("surfaceSeed",state["points"][1])
            state["points"][-1]=aq.initial(p)["points"][-1]
            aq.schedule(p,[0],root,state,run=worker)
            self.assertEqual(seen[4:],[(3,[2])])
            self.assertEqual(state["points"][-1]["status"],"converged")

    def test_seed_provenance_and_projection(self):
        p=plan()
        pts=aq.initial(p)["points"]
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            for i,row in enumerate(pts[:2]):
                path=root/f'p{i:04d}-0001-0123456789'
                path.mkdir()
                q=row["q"]
                (path/"state.npz").write_bytes(b"opaque")
                (path/"result.json").write_text(json.dumps(dict(
                    xyz=[[0.,0.,0.],[q,0.,0.],[-.25,.95+.005*i,0.]],q=q,
                    gradient=1.e-6,converged=True,overlap=.999)))
                row.update(folder=path.name,files={f.name:aq.digest(f) for f in path.iterdir()},
                           status="converged")
            src=aq._neighbours(p,pts,aq._chains(p,pts),2)
            x,prev,folder,source,seed=relax._entry(root,p,pts[2],src)
            self.assertEqual(seed["indices"],[1,0])
            np.testing.assert_array_equal(x[0],prev[0])
            self.assertAlmostEqual(relax.coordinate(x,p['coordinate'])[0],1.04)
            self.assertAlmostEqual(x[2,1],.96)
            with self.assertRaises(ValueError):
                relax._entry(root,p,pts[2],src[::-1])
            (folder/"state.npz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError,"checkpoint changed"):
                relax._entry(root,p,pts[2],src)

    def test_rotation_does_not_hide_a_force(self):
        p=plan()
        x=np.asarray([a[1:] for a in p["atoms"]])
        u=relax.normal(x,p)[1]
        rigid=np.cross([.0,.0,.00005],x)
        lane=dict(rejected=0,trust=.06)
        for frozen in ([0],[]):
            dx=relax._quadrature_step(x,rigid,lane,[],[(1,0),(2,0)],frozen,u)
            new=relax.project(x+dx,p,p["targets"][0])
            self.assertLess(np.vdot(rigid,dx),0.)
            self.assertLessEqual(np.linalg.norm(dx,axis=1).max(),lane["trust"])
            if frozen:
                np.testing.assert_array_equal(new[0],x[0])
                np.testing.assert_allclose(np.linalg.norm(new[None]-new[:,None],axis=2),
                                           np.linalg.norm(x[None]-x[:,None],axis=2),atol=1.e-13,rtol=0)
            back=relax._quadrature_step(x,rigid,dict(lane,rejected=1),[],[(1,0),(2,0)],frozen,u)
            self.assertLess(np.linalg.norm(back),np.linalg.norm(dx))

    def test_response_domain(self):
        from pyscf import __version__
        p=plan(followSurface=False,method="PBE0")
        self.assertEqual(relax._tight_rks(p),__version__=="2.15.1")
        for change in (dict(method="HF"),dict(method="B3LYP"),dict(multiplicity=2),
                       dict(gradient=1.e-4),dict(charges=[[1.,0.,0.,5.]]),dict(atoms=p["atoms"]*5)):
            self.assertFalse(relax._tight_rks(dict(p,**change)))


    def test_transport_positive_tangent_only(self):
        x=np.zeros((3,3))
        u=x.copy()
        u[1,0]=1.
        s=x.copy()
        s[2,1]=1.
        h=relax._update_history(x,x,u,None,dict(secants=[(s+u,s),(u,u),(s,-s)]))
        self.assertEqual(len(h),1)
        np.testing.assert_allclose(h[0],[s,s])


if __name__=="__main__":
    unittest.main()
