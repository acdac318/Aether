"""Repack current densities exactly once and keep the strict verification pass."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto

here=Path(__file__).resolve().parent
src=here/'multicomponent.py' if (here/'multicomponent.py').is_file() else here.parent/'bridge/multicomponent.py'
neo=runpy.run_path(str(src))
Pair=neo['_PairProduct']


@patch.dict(os.environ,AETHER_NEO_JOINT_PACK='1',AETHER_PACKED_MIXED='1',AETHER_JOINT_NEO='1')
class EnergyPairTests(unittest.TestCase):
    def test_sums_and_fields(self):
        rng=np.random.default_rng(371)
        def product(n,m):
            return Pair(rng.normal(size=(n*(n+1)//2,m*(m+1)//2)),n,m)
        for sizes in ((3,4),(4,3,5),(3,4,4,3)):
            n=7
            ps=[dict(eri=product(n,m),h=rng.normal(size=(m,m))) for m in sizes]
            nn={(i,j):product(sizes[i],sizes[j]) for j in range(len(ps)-1,0,-1) for i in range(j)}
            fields=neo['_joint_pair_plan'](ps,nn,n)
            core=rng.normal(size=(n,n))
            for _ in range(3):
                de=rng.normal(size=(n,n))
                dp=[rng.normal(size=(m,m)) for m in sizes]
                before,after=[],[]
                h=core-sum(neo['left'](p['eri'],d) for p,d in zip(ps,dp))
                fp=neo['_nuclear_fields'](ps,nn,de,dp,before)
                with patch.object(Pair,'_pack',side_effect=Pair._pack) as pack:
                    actual,sites=fields(core,de,dp,after)
                    self.assertEqual(pack.call_count,len(ps)+1)
                self.assertEqual(before,after)
                np.testing.assert_array_equal(actual,h)
                for a,b in zip(sites,fp):
                    np.testing.assert_array_equal(a,b)

    def test_fixed_and_moving_classical_charges(self):
        templates={}
        for heavy,tail in ((.1,.925),(.1,.935),(.102,.93)):
            mol=gto.M(atom=[('N',(0.,0.,heavy)),('H',(-.469,.812,-.271)),
                            ('H',(-.469,-.812,-.271)),('H',(tail,0.,-.271))],
                      basis='sto-3g',unit='Angstrom',verbose=0,max_memory=768)
            plan=neo['_scan_mixed'](mol,[1,2],('H','D'),3,templates)
            for isotope in ('H','D'):
                for site in (1,2):
                    args=(mol,site,isotope,[0,3])
                    cached=neo['nucleus'](*args,compact=True,templates=templates,scan_mixed=plan)
                    direct=neo['nucleus'](*args,compact=True)
                    self.assertEqual(cached['h'].tobytes(),direct['h'].tobytes())

    def test_exact_scan_carry_and_final_verification(self):
        def run(mode,sites,accept):
            states=[]
            prev=None
            templates={}
            with patch.dict(os.environ,AETHER_NEO_JOINT_PACK=mode), \
                    patch.object(Pair,'_pack',side_effect=Pair._pack) as pack:
                for x in (.95,.96,.945):
                    mol=gto.M(atom=[('O',(0.,0.,0.)),('H',(-.24,.93,0.)),('H',(x,0.,0.))],
                              basis='sto-3g',unit='Angstrom',verbose=0,max_memory=768)
                    result=neo['energy_path'](mol,sites,('H','D'),100,prev,float('inf'),
                         _fixed_count=2,_site_templates=templates,accept=accept)
                    self.assertIsNotNone(result)
                    data,prev,warm=result
                    states.append((data,warm,prev[1].tobytes(),[a.tobytes() for a in prev[2]]))
                return states,pack.call_count
        for sites,accept in (([2,3],'state'),([3,2],'energy'),([2],'state')):
            with self.subTest(sites=sites,accept=accept):
                before,old=run('off',sites,accept)
                after,new=run('1',sites,accept)
                self.assertEqual(before,after)
                if len(sites)>1:
                    self.assertLess(new,old)
                    self.assertGreaterEqual(new,6*6)
                else:
                    self.assertEqual(old,new)


if __name__=='__main__':
    unittest.main(verbosity=2)
