"""PB4-D fixed/moving electron-nuclear integrals and public H/D scans."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

from pyscf import gto

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'python/src'))
import aether_research as ae

neo=runpy.run_path(str(root/'bridge/multicomponent.py'))


def inputs(key,n):
    O=dict(el="O",x=0.,y=0.,z=0.)
    H=dict(el="H",x=-.24,y=.93,z=0.)
    base=[O,H]
    if key=="ammonia":
        base=[dict(O,el="N",z=.116),dict(H,x=-.469,y=.812,z=-.271),dict(H,x=-.469,y=-.812,z=-.271)]
    frames=[base+[dict(H,x=.95+.01*i,y=0.)] for i in range(n)]
    return dict(geometries=frames)


def molecule(frame,basis):
    return gto.M(atom=[(a['el'],tuple(a[k] for k in 'xyz')) for a in frame],
                 basis=basis,unit='Angstrom',verbose=0,max_memory=768)

@patch.dict(os.environ,AETHER_NEO_SCAN_MIXED="1")
class MixedReuse(unittest.TestCase):
    def test_direct_integrals_and_identity(self):
        make_plan=neo['_scan_mixed']
        frames=inputs('water',3)['geometries']
        templates={}
        cache=None
        for basis,frame,hit in (('sto-3g',frames[0],False),('sto-3g',frames[1],True),
                                ('6-31g',frames[1],False),('6-31g',frames[0],True),
                                ('cc-pvdz',frames[0],False),('cc-pvdz',frames[2],True),
                                ('cc-pvdz',[frames[0][0],dict(frames[0][1],y=.935),frames[0][2]],False)):
            mol=molecule(frame,basis)
            plan=make_plan(mol,[1,2],('H','D'),2,templates)
            self.assertIsNotNone(plan)
            self.assertEqual(plan[-1] is cache,hit)
            cache=plan[-1]
            for isotope in ('H','D'):
                for site in (1,2):
                    p=neo['nucleus'](mol,site,isotope,[0],compact=True,
                                     templates=templates,scan_mixed=plan)
                    direct=neo['pair'](mol,p['mol'],True).operator
                    self.assertEqual(p['eri'].operator.shape,direct.shape)
                    self.assertEqual(p['eri'].operator.tobytes(),direct.tobytes())
            self.assertEqual(set(cache),{(1,'H'),(1,'D')})
            self.assertTrue(all(not matrix.flags.writeable for matrix in cache.values()))
        self.assertIsNone(make_plan(mol,[2],('H','D'),2,templates))
        self.assertIsNone(make_plan(mol,[1,2],('H','D'),2,None))
        mol.max_memory=1
        self.assertIsNone(make_plan(mol,[1,2],('H','D'),2,templates))

    def test_two_moving_atoms_and_changed_sites(self):
        frames=inputs("ammonia",2)["geometries"]
        frames[1][2]["x"]+=.01
        store={}
        for idx,frame in enumerate(frames):
            mol=molecule(frame,"sto-3g")
            plan=neo["_scan_mixed"](mol,[1,2,3],("H","D"),2,store)
            self.assertEqual(len(plan[-1]),2*idx)
            for iso in ("H","D"):
                n=neo["nucleus"](mol,1,iso,[0],compact=True,templates=store,scan_mixed=plan)
                self.assertEqual(n["eri"].operator.tobytes(),neo["pair"](mol,n["mol"],True).operator.tobytes())
        newplan=neo["_scan_mixed"](mol,[1,2],("H",),2,store)
        self.assertFalse(newplan[-1])

    def test_scan_with_reordered_atoms(self):
        frames=[[c,a,b] for a,b,c in inputs("water",3)["geometries"]]
        def calculate(flag):
            with patch.dict(os.environ,AETHER_NEO_SCAN_MIXED=flag):
                out=ae.neo_scan(frames,[1,3],basis="sto-3g",cores=1,workers=1,memoryMB=768,
                                maxCycle=100,maxSeconds=180,reuse=True,integral_reuse=True,
                                predictor="joint",energy_only=True,energy_options={"accept":"state"})
            out.pop("elapsedSeconds")
            for row in out["points"]:
                row.pop("elapsedSeconds")
                self.assertTrue(row["neo"]["H"]["converged"] and row["neo"]["D"]["converged"])
            return out
        self.assertEqual(calculate("1"),calculate("0"))


if __name__=="__main__":
    unittest.main()
