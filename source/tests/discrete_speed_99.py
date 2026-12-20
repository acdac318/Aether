"""Exact enumerators, active-space reuse and scalar SCF guard tests."""
from pathlib import Path
from itertools import product, combinations
import unittest
import runpy
import json
import statistics
import math
import time
import sys
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[1]
def load(k):return runpy.run_path(str(ROOT/'bridge'/(k+'.py')))
ice=load('ice_rules')
sweep=load('isotope_sweep')
control=load('scf_control')

class Tests(unittest.TestCase):
    def test_scf(self):
        stop=control['reached']
        self.assertTrue(stop(-1.e-11,1.e-9,1.e-10,1.e-8))
        for delta,res in [(None,0.),(0.,None),(1.e-10,0.),(-1.,0.),(0.,math.nan),(0.,-1.),(0.,1.e-5)]:
            self.assertFalse(stop(delta,res,1.e-10,1.e-8))
        class Device:
            ndim=0
            transfers=0
            def __float__(self):
                self.transfers+=1
                return 1.e-10
        scalar=Device()
        audit=control['StageAudit']()
        for en in (-1.,-1.1,-1.10000000001):
            audit.observe(en,dict(norm_gorb=scalar))
        self.assertEqual(scalar.transfers,0)
        self.assertTrue(audit.report(1.e-9,None)['withinTolerance'])
        self.assertEqual(scalar.transfers,1)

    def test_ice(self):
        reference=set()
        for row in product(list(combinations(range(4),2)),repeat=4):
            if all(sum(j in a for a in row)==2 for j in range(4)):
                reference.add(sum(1<<(4*i+j) for i,a in enumerate(row) for j in a))
        found=list(ice['_donors']())
        self.assertEqual(len(found),90)
        self.assertEqual(set(found),reference)
        self.assertEqual(ice['ic_orbits']()[:2],(90,192))
        self.assertEqual(len(ice['ic_orbits']()[2]),4)
        print('Donor diagram nodes including terminals',len(ice['_donor_bdd']()[1]))
        base=ROOT/'work/batch98/before/ice_rules.py'
        if base.exists():
            old=runpy.run_path(str(base))['ic_orbits']
            new=ice['ic_orbits']
            self.assertEqual(old(),new())
            times=[[],[]]
            for i in range(20):
                for j in (i%2,1-i%2):
                    f=[old,new][j];f.cache_clear()
                    t=time.perf_counter(); f(); times[j].append(1000*(time.perf_counter()-t))
            print('Uncached Ic ms, medians',*[statistics.median(v) for v in times])

    def test_masks(self):
        for n in range(1,11):
            for k in range(1,n+1):
                self.assertEqual(list(sweep['_isotope_masks'](n,k)),
                                 [i for i in range(1<<n) if i.bit_count()<=k])
        self.assertEqual(len(list(sweep['_isotope_masks'](32,2))),529)

    def test_subsets(self):
        q=json.loads((ROOT/'examples/isotope-sweep.json').read_text(encoding='utf-8'))
        q['surface'].update(coordinates=q['surface']['coordinates'][:3],couplings=[])
        spec=dict(kind='isotopeSweep',surface=q['surface'])
        a=sweep['calculate'](spec)
        b=sweep['calculate'](dict(spec,maxDeuteriums=2))
        self.assertEqual(b['patterns'],7)
        self.assertEqual(b['table']['rows'],[r for r in a['table']['rows'] if r[1]<=2])
        self.assertIsNone(b['fullDActionChange'])
        with self.assertRaises(ValueError):sweep['calculate'](dict(spec,maxDeuteriums=0))
    
    def test_repeat_candidate(self):
        q=dict(kind='activeSpace',atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=0.,y=0.,z=1.6)],
               basis='sto-3g',methods=['AVAS'],labels=['Li 2s','H 1s'],thresholds=[.1,.1])
        a=load('active_design')['calculate'](q)
        self.assertEqual(a['reusedCandidates'],1,a['candidates'])
        self.assertEqual(a['successfulSolves'],1)
        self.assertEqual(a['candidates'][0]['energyHa'],a['candidates'][1]['energyHa'])
        self.assertIsNot(a['candidates'][0]['orbitalEntropyNats'],a['candidates'][1]['orbitalEntropyNats'])

if __name__=='__main__':unittest.main()
