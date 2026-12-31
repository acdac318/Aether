"""PB4-D pair cache safety, memory and exact verification in small NEO scans."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib

here=Path(__file__).resolve().parent
src=here/'multicomponent.py' if (here/'multicomponent.py').is_file() else here.parent/'bridge/multicomponent.py'
neo=runpy.run_path(str(src))
plan=neo['_scan_repulsion']
solve=neo['energy_path']


def ethane(stretch=0.):
    atoms=[('C',(-.77,0.,0.)),('C',(.77,0.,0.))]
    for sign in (-1,1):
        for y,z in ((1.03,0.),(-.515,.892),(-.515,-.892)):
            atoms.append(('H',(sign*1.13,y*sign,z*sign)))
    atoms[-1]=('H',(1.13+stretch,-.515,-.892))
    return gto.M(atom=atoms,basis='sto-3g',unit='Angstrom',verbose=0,max_memory=768)


@patch.dict(os.environ,AETHER_NEO_JOINT_PACK='1',AETHER_PACKED_MIXED='1',AETHER_JOINT_NEO='1',
            AETHER_NEO_EXTENDED_SCAN='1')
class FixedPairTests(unittest.TestCase):
    def test_reservation_limit_and_partial_invalidation(self):
        mol=ethane()
        ids=list(range(2,8))
        templates={}
        def reserve(m=mol,order=ids,isotopes=('H','D'),fixed=7):
            return plan(m,order,isotopes,fixed,templates)
        keys,cache=reserve()
        self.assertEqual(len(keys),12)
        self.assertEqual(len(set(keys.values())),12)
        self.assertTrue(all(i<j<5 for sym,i,j in keys))
        self.assertEqual(sum(sym=='D' for sym,i,j in keys),6)
        written={key:object() for key in keys.values()}
        cache.update(written)
        # Moving a non-selected centre preserves the entire eligible subset.
        again,unchanged=reserve(ethane(.02))
        self.assertEqual(again,keys)
        self.assertEqual(unchanged,written)
        # A one-ULP change is enough to invalidate exactly the affected entries.
        pos=mol.atom_coords()
        pos[2,0]=np.nextafter(pos[2,0],np.inf)
        moved=mol.set_geom_(pos,unit='Bohr',inplace=False)
        new,current=reserve(moved)
        for token,key in keys.items():
            if token[1]==0:
                self.assertNotEqual(key,new[token])
                self.assertNotIn(key,current)
            else:
                self.assertIs(written[key],current[key])
        current.update({key:object() for key in new.values()})
        # Reversing all ordered pairs cannot match an existing operator.
        _,rev=reserve(moved,ids[::-1])
        self.assertFalse(rev)
        orig,_=reserve()
        rev.update(written)
        # A changed isotope list drops all obsolete D entries.
        labels,one=reserve(isotopes=('H',))
        self.assertEqual(len(labels),10)
        self.assertEqual(set(one),{orig[t] for t in orig if t[0]=='H'})
        mol.max_memory=256
        reduced,kept=reserve()
        self.assertEqual(len(reduced),4)
        self.assertTrue(set(kept)<=set(reduced.values()))
        mol.max_memory=50
        self.assertEqual(reserve(),({},{}))
        self.assertNotIn('fixed_repulsion',templates)

    def test_invalid_or_ambiguous_centres_do_not_share(self):
        mol=ethane()
        ids=list(range(2,8))
        pos=mol.atom_coords()
        pos[3]=pos[2]
        coincident=mol.set_geom_(pos,unit='Bohr',inplace=False)
        for test_mol,sites in ((mol,[2,2,3]),(mol,[1,2,3]),(coincident,ids)):
            templates={'fixed_repulsion':{'stale':object()}}
            self.assertEqual(plan(test_mol,sites,('H','D'),7,templates),({},{}))
            self.assertNotIn('fixed_repulsion',templates)
        self.assertEqual(plan(mol,ids,('H','D'),7,None),({},{}))

    def test_reordered_ethane_matches_direct_with_final_checks(self):
        def run(use_cache):
            templates={}
            calls=[]
            pair=neo['pair']
            def count(a,b,*args):
                if a.natm==b.natm==1:
                    calls.append((a,b))
                return pair(a,b,*args)
            def off(*args):
                return {},{}
            states=[]
            with patch.dict(solve.__globals__,pair=count,_scan_repulsion=plan if use_cache else off):
                prev=None
                for dx in (0.,.01):
                    result=solve(ethane(dx),[8,4,3,7,6,5],('H','D'),100,prev,float('inf'),
                                 _site_templates=templates,_fixed_count=7,accept='state')
                    self.assertIsNotNone(result)
                    row,prev,warm=result
                    for iso in ('H','D'):
                        self.assertTrue(row[iso]['converged'])
                        self.assertLess(row[iso]['verificationDeltaHa'],1.e-11)
                        for field in ('jointResidual','nuclearResidual','deltaDensity'):
                            self.assertLess(row[iso][field],1.e-8)
                    states.append((row,warm,prev[1].tobytes(),[d.tobytes() for d in prev[2]]))
                    if use_cache:
                        ops=templates['fixed_repulsion'].values()
                        self.assertEqual(len(ops),12)
                        self.assertLessEqual(sum(p.operator.nbytes for p in ops),7680000)
                        self.assertFalse(any(p.operator.flags.writeable for p in ops))
            return states,len(calls)
        with lib.with_omp_threads(1):
            direct,before=run(False)
            cached,after=run(True)
        self.assertEqual(direct,cached)
        self.assertEqual(before,60)
        self.assertEqual(after,48)


if __name__=='__main__':
    unittest.main(verbosity=2)
