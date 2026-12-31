"""Paired NEO scan buffers refresh every moving row and preserve snapshot callers."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

from pyscf import gto,lib

here=Path(__file__).resolve().parent
src=here/'multicomponent.py' if (here/'multicomponent.py').is_file() else here.parent/'bridge/multicomponent.py'
neo=runpy.run_path(str(src))
IDS=[1,2,4,5,7,8]
LABELS=('H','D')


def cluster(dx=0.,memory=384,dy=0.):
    atoms=[]
    for x in (0.,2.96,5.92):
        atoms.extend([('O',(x,0.,0.)),('H',(x-.24,.93,0.)),('H',(x+.95,0.,0.))])
    atoms[-1]=('H',(6.87+dx,0.,0.))
    atoms[1]=('H',(-.24,.93+dy,0.))
    return gto.M(atom=atoms,basis='6-31g',unit='Angstrom',verbose=0,max_memory=memory)


@patch.dict(os.environ,AETHER_NEO_SCAN_MIXED='1',AETHER_NEO_SCAN_BUFFERS='1',
            AETHER_JOINT_NEO='1',AETHER_PACKED_MIXED='1')
class MixedBuffers(unittest.TestCase):
    def test_every_moving_ao_refreshed_and_differential_memory(self):
        templates={}
        make=neo['_scan_mixed']
        previous={}
        for frame,(dx,mem,expected) in enumerate(((0.,384,8),(.01,384,8),(-.02,384,8),(.04,256,4))):
            mol=cluster(dx,mem)
            plan=make(mol,IDS,LABELS,8,templates,_borrow=True)
            self.assertTrue(templates['mixed_borrow'])
            self.assertEqual(len(plan[4]),expected)
            cache=plan[-1]
            if frame in (1,2):
                self.assertEqual(set(previous),set(cache))
                for key,saved in cache.items():
                    self.assertIs(saved,previous[key])
            else:
                self.assertFalse(cache)
            for iso in LABELS:
                for site in IDS:
                    args=(mol,site,iso,[0,3,6])
                    obj=neo['nucleus'](*args,compact=True,templates=templates,scan_mixed=plan)
                    direct=neo['nucleus'](*args,compact=True)
                    self.assertEqual(obj['h'].tobytes(),direct['h'].tobytes())
                    matrix=obj['eri'].operator
                    self.assertEqual(matrix.tobytes(),direct['eri'].operator.tobytes())
                    if (site,iso) in plan[4]:
                        self.assertIs(matrix,cache[site,iso])
                        self.assertFalse(matrix.flags.writeable)
                    del obj,direct,matrix
            self.assertEqual(set(cache),set(plan[4]))
            own=[sum(a.nbytes for (i,k),a in cache.items() if k==iso) for iso in LABELS]
            self.assertEqual(*own)
            active=8*276*(mol.nao*(mol.nao+1)//2)*len(IDS)
            extra=sum(a.nbytes for _,a in templates['fixed_one_body'].values())
            extra+=8*276*mol.nao*(mol.nao-plan[2])
            self.assertLessEqual(max(own)+extra,int(.02*mem*1.e6))
            self.assertLessEqual(active-own[0]+sum(own)+extra,active+int(.02*mem*1.e6))
            previous=dict(cache)

    def test_invalidate_and_do_not_alias_snapshot_callers(self):
        templates={}
        make=neo['_scan_mixed']
        mol=cluster()
        for geom,isotopes in ((mol,LABELS),(cluster(dy=.01),LABELS),(cluster(dy=.01),LABELS[::-1])):
            plan=make(geom,IDS,isotopes,8,templates,_borrow=True)
            self.assertTrue(templates['mixed_borrow'])
            self.assertFalse(plan[-1])
            neo['nucleus'](geom,1,'H',[0,3,6],compact=True,templates=templates,scan_mixed=plan)
            self.assertIn((1,'H'),plan[-1])
        plan=make(mol,IDS,LABELS,8,templates)
        self.assertFalse(templates['mixed_borrow'])
        first=neo['nucleus'](mol,1,'H',[0,3,6],compact=True,templates=templates,scan_mixed=plan)
        op=first['eri'].operator
        saved=op.tobytes()
        self.assertIsNot(op,plan[-1][1,'H'])
        for borrowed in (False,True):
            geom=cluster(.02)
            plan=make(geom,IDS,LABELS,8,templates,_borrow=borrowed)
            new=neo['nucleus'](geom,1,'H',[0,3,6],compact=True,templates=templates,scan_mixed=plan)
            self.assertNotEqual(new['eri'].operator.tobytes(),saved)
            self.assertEqual(op.tobytes(),saved)

    def test_multiple_moving_sites_keep_prefix_snapshots(self):
        mol=cluster()
        templates={}
        make=neo['_scan_mixed']
        self.assertIsNotNone(make(mol,IDS,LABELS,8,templates,_borrow=True))
        self.assertTrue(templates['mixed_borrow'])
        self.assertIsNotNone(make(mol,IDS,LABELS,7,templates,_borrow=True))
        self.assertFalse(templates['mixed_borrow'])
        self.assertFalse(templates['mixed_blocks'])

    def test_scope_and_memory_fallback(self):
        templates={}
        make=neo['_scan_mixed']
        mol=cluster()
        for ids,iso,mem in ((IDS,('H',),384),(IDS,LABELS,1024),(IDS[:4],LABELS,384),
                            (IDS[:-1]+[1],LABELS,384),(IDS,('H','H'),384)):
            mol.max_memory=mem
            self.assertIsNotNone(make(mol,ids,iso,8,templates,_borrow=True))
            self.assertFalse(templates['mixed_borrow'])
        mol.max_memory=384
        with patch.dict(os.environ,AETHER_NEO_SCAN_BUFFERS='off'):
            self.assertIsNotNone(make(mol,IDS,LABELS,8,templates,_borrow=True))
            self.assertFalse(templates['mixed_borrow'])
        self.assertIsNotNone(make(mol,IDS,LABELS,8,templates,_borrow=True))
        self.assertTrue(templates['mixed_borrow'])
        mol.max_memory=1
        self.assertIsNone(make(mol,IDS,LABELS,8,templates,_borrow=True))
        self.assertFalse(any(k in templates for k in ('mixed_blocks','mixed_signature','mixed_borrow')))


if __name__=='__main__':
    lib.num_threads(1)
    unittest.main()
