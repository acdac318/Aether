"""Fixed mixed prefixes share a bounded budget. Nuclear seed fields last one trial."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto,lib

here=Path(__file__).resolve().parent
src=here/'multicomponent.py' if (here/'multicomponent.py').is_file() else here.parent/'bridge/multicomponent.py'
neo=runpy.run_path(str(src))

def cluster(dx=0.,memory=256):
    atoms=[]
    for x in (0.,2.96,5.92):
        atoms.extend([('O',(x,0.,0.)),('H',(x-.24,.93,0.)),('H',(x+.95,0.,0.))])
    atoms[-1]=('H',(6.87+dx,0.,0.))
    return gto.M(atom=atoms,basis='6-31g',unit='Angstrom',verbose=0,max_memory=memory)

@patch.dict(os.environ,AETHER_NEO_SCAN_MIXED='1',AETHER_NEO_JOINT_PACK='1',
            AETHER_JOINT_NEO='1',AETHER_PACKED_MIXED='1')
class ScanSeedAndPrefixes(unittest.TestCase):
    def test_partial_cache_and_budget_changes(self):
        make=neo['_scan_mixed']
        ids=[1,2,4,5,7,8]
        templates={}
        for dx,mem in ((0.,256),(.01,256),(.02,180)):
            mol=cluster(dx,mem)
            plan=make(mol,ids,('H','D'),8,templates)
            self.assertIsNotNone(plan)
            nf=plan[2]
            for isotope in ('H','D'):
                for site in ids:
                    args=(mol,site,isotope,[0,3,6])
                    candidate=neo['nucleus'](*args,compact=True,templates=templates,scan_mixed=plan)
                    fresh=neo['nucleus'](*args,compact=True)
                    self.assertEqual(candidate['h'].tobytes(),fresh['h'].tobytes())
                    self.assertEqual(candidate['eri'].operator.tobytes(),fresh['eri'].operator.tobytes())
            cache=templates['mixed_blocks']
            self.assertEqual(len(cache),3 if mem==256 else 2)
            self.assertEqual(len(templates['fixed_one_body']),10)
            self.assertTrue(all(not a.flags.writeable for a in cache.values()))
            used=sum(a.nbytes for a in cache.values())+sum(
                a.nbytes for _,a in templates['fixed_one_body'].values())
            self.assertLessEqual(used+8*276*mol.nao*(mol.nao-nf),int(.02*mem*1.e6))
        mol.max_memory=1
        self.assertIsNone(make(mol,ids,('H','D'),8,templates))
        self.assertNotIn('mixed_blocks',templates)
        self.assertNotIn('fixed_one_body',templates)

    def test_reuse_with_changed_isotope_order_and_warm_geometry(self):
        solve=neo['energy_path']
        direct=neo['_nuclear_fields']
        pack=neo['_joint_pair_plan']
        def run(symbols,force_direct):
            trials=[]
            verification=[]
            def checked(func,ps):
                def wrapped(*args,**kwargs):
                    initial=kwargs.get('initial')
                    if initial is not None:
                        de=args[1] if func is not direct else args[2]
                        self.assertEqual(len(initial),len(ps))
                        for a,p in zip(initial,ps):
                            fresh=p['h']-neo['right'](p['eri'],de)
                            self.assertEqual(a.tobytes(),fresh.tobytes())
                        trials.append(len(initial))
                    elif func is direct:
                        verification.append(len(ps))
                    if force_direct:
                        kwargs.pop('initial',None)
                    return func(*args,**kwargs)
                return wrapped
            def plan(ps,*args,**kwargs):
                fields=pack(ps,*args,**kwargs)
                self.assertIsNotNone(fields)
                return checked(fields,ps)
            def direct_fields(ps,*args,**kwargs):
                return checked(direct,ps)(ps,*args,**kwargs)
            rows=[]
            prev=None
            templates={}
            with patch.dict(solve.__globals__,_nuclear_fields=direct_fields,_joint_pair_plan=plan):
                for dx in (0.,.01):
                    m=gto.M(atom=[('O',(0.,0.,0.)),('H',(-.24,.93+.002*dx,0.)),
                                  ('H',(.95+dx,0.,0.))],basis='sto-3g',unit='Angstrom',verbose=0)
                    result=solve(m,[3,2],symbols,100,prev,float('inf'),
                                 _fixed_count=1,_site_templates=templates,accept='state')
                    self.assertIsNotNone(result)
                    data,prev,warm=result
                    self.assertEqual(warm,dx!=0.)
                    for r in data.values():
                        self.assertLess(r['verificationDeltaHa'],1.e-11)
                        for k in ('jointResidual','nuclearResidual','deltaDensity'):
                            self.assertLess(r[k],1.e-8)
                    rows.append((data,prev[1].tobytes(),[a.tobytes() for a in prev[2]]))
            # Two uses in each cold isotope. First isotope is warm only on frame two.
            self.assertEqual(len(trials),2*(len(symbols)*2-1))
            self.assertEqual(len(verification),2*len(symbols))
            return rows
        with lib.with_omp_threads(1):
            for symbols in (('H','D'),('D','H'),('D',)):
                with self.subTest(isotopes=symbols):
                    self.assertEqual(run(symbols,True),run(symbols,False))

if __name__=='__main__':
    unittest.main(verbosity=2)
