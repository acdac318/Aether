"""Coverage for strict state verification of >4 sites and uncached AO layouts."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib

here=Path(__file__).resolve().parent
src=here/'multicomponent.py' if (here/'multicomponent.py').is_file() else here.parent/'bridge/multicomponent.py'
neo=runpy.run_path(str(src))
Pair=neo['_PairProduct']

@patch.dict(os.environ,AETHER_NEO_JOINT_PACK='1',AETHER_PACKED_MIXED='1',AETHER_JOINT_NEO='1',
            AETHER_NEO_EXTENDED_SCAN='1')
class ManySiteTests(unittest.TestCase):
    def test_independent_layouts_and_mismatch(self):
        rng=np.random.default_rng(771)
        def product(n,m):
            return Pair(rng.normal(size=(n*(n+1)//2,m*(m+1)//2)),n,m)
        for n,sizes in ((42,[3,4]),(12,[3]*5),(43,[2,3,4,3,5,2,3,4])):
            ps=[dict(eri=product(n,m),h=rng.normal(size=(m,m))) for m in sizes]
            nn={(i,j):product(sizes[i],sizes[j]) for i in range(len(ps)) for j in range(i+1,len(ps))}
            plan=neo['_joint_pair_plan']
            self.assertIsNone(plan(ps,nn,n))
            fields=plan(ps,nn,n,scan=True)
            core=rng.normal(size=(n,n))
            for _ in range(2):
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
            product2=ps[-1]['eri']
            product2.x=(*product2.x[:3],product2.x[3][::-1])
            self.assertIsNone(plan(ps,nn,n,scan=True))

    def test_expanded_state_only(self):
        atoms=[]
        for x in (0.,2.96,5.92):
            atoms.extend([('O',(x,0.,0.)),('H',(x-.24,.93,0.)),('H',(x+.95,0.,0.))])
        mol=gto.M(atom=atoms,basis='sto-3g',unit='Angstrom',verbose=0,max_memory=768)
        args=(mol,[3,5,6,8,9],('H','D'),100,None,float('inf'))
        solve=neo['energy_path']
        self.assertIsNone(solve(*args,accept='energy'))
        with patch.dict(os.environ,AETHER_NEO_EXTENDED_SCAN='off'):
            self.assertIsNone(solve(*args))
        def run(mode):
            with patch.dict(os.environ,AETHER_NEO_JOINT_PACK=mode), \
                    patch.object(Pair,'_pack',side_effect=Pair._pack) as pack:
                result=solve(*args)
                self.assertIsNotNone(result)
                data,carry,warm=result
                self.assertFalse(warm)
                for iso in ('H','D'):
                    row=data[iso]
                    self.assertTrue(row['converged'])
                    self.assertEqual(row['acceptance'],'state')
                    self.assertLess(row['verificationDeltaHa'],1.e-11)
                    for field in ('jointResidual','nuclearResidual','deltaDensity'):
                        self.assertLess(row[field],1.e-8)
                return (data,carry[1].tobytes(),[a.tobytes() for a in carry[2]]),pack.call_count
        with lib.with_omp_threads(1):
            old,full=run('off')
            new,shared=run('1')
        self.assertEqual(old,new)
        self.assertLess(shared,full)
        self.assertGreaterEqual(shared,2*(5*2+5*4))

if __name__=='__main__':
    unittest.main(verbosity=2)
