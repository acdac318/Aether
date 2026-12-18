"""Ground-channel overlap, rates, input checks and JSON CLI."""
import copy
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import unittest

from scipy.constants import elementary_charge,hbar,k

root = Path(__file__).resolve().parents[1]
script = root/'tools'/'neo_pcet.py'
pcet = runpy.run_path(str(script))
calculate = pcet['calculate']


def record(label,x):
    a = 2 if label=='H' else 3
    q = dict(atom=2,isotope=label,centroidA=[x*.52917721,0,0],densityAO=[[1.]],
             densityBasis=dict(exponents=[a],coefficients=[[(2*a/math.pi)**.75]+[0]*9],
                               originBohr=[x,0,0],bohrA=.52917721))
    return dict(kind='NEO-HF',method='NEO-HF',basis='test',nuclearBasis='test',
                nuclei=[q],charge=0,multiplicity=1,converged=True,
                atoms=[dict(el='F',x=-1,y=0,z=0),dict(el='H',x=x*.52917721,y=0,z=0),
                       dict(el='F',x=1,y=0,z=0)])


def case():
    obj = dict(lambdaEV=.5,couplingEV=.001,diabaticEvidence='Synthetic normalized spherical Gaussians for code testing')
    for label in ('H','D'):
        obj[label] = dict(donor=record(label,-.25),acceptor=record(label,.25),deltaGEV=-.1)
    return obj


class GroundPCET(unittest.TestCase):
    def test_gaussian_and_marcus(self):
        r = calculate(case())
        kt = k*298.15/elementary_charge
        pref = (2*math.pi*elementary_charge/hbar)*1e-6/math.sqrt(4*math.pi*.5*kt)
        for label,a in [('H',2),('D',3)]:
            overlap = math.exp(-a*.5**2)
            self.assertAlmostEqual(r[label]['overlapSquared'],overlap,places=13)
            self.assertAlmostEqual(r[label]['ratePerSecond']/(pref*overlap*math.exp(-.08/kt)),1,places=12)
        self.assertAlmostEqual(r['kie'],math.exp(.25),places=13)

    def test_cli(self):
        proc = subprocess.run([sys.executable,'-I','-B',str(script)],input=json.dumps(case()),capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        self.assertAlmostEqual(json.loads(proc.stdout)['kie'],math.exp(.25),places=12)

    def test_invalid_pairs(self):
        for problem in ['geometry','identity','evidence','isotope','density','orientation']:
            s = case()
            if problem=='geometry':
                s['D']['donor']['atoms'][0]['z'] += .001
            if problem=='identity':
                s['H']['donor']=s['H']['acceptor']
            if problem=='evidence':
                del s['diabaticEvidence']
            if problem=='isotope':
                s['D']=s['H']
            if problem=='density':
                s['H']['donor']['nuclei'][0]['densityAO']=[[.9]]
            if problem=='orientation':
                d = s['D']
                d['acceptor'],d['donor']=d['donor'],d['acceptor']
            with self.subTest(problem=problem),self.assertRaises(ValueError):
                calculate(s)

    def test_full_pb4d_overlap(self):
        # Independent check against PySCF AO overlaps, including p and d functions.
        import numpy as np
        from pyscf import gto
        theory = runpy.run_path(str(root/'bridge'/'theory.py'))
        neo = runpy.run_path(str(root/'bridge'/'multicomponent.py'))
        r = theory['calculate'](dict(kind='NEO-HF',atoms=[dict(el='H',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=.75)],
                                       nuclei=[dict(atom=2,isotope='H')]),True)
        s = r['nuclei'][0]
        self.assertAlmostEqual(pcet['overlap_squared'](s,s),1.,places=12)
        data = case()
        data['H']['donor']=data['H']['acceptor']=r
        with self.assertRaisesRegex(ValueError,'Identical'):
            calculate(data)
        # Rigidly translated copy solely for a mathematical overlap identity.
        t = copy.deepcopy(s)
        delta = np.array([.4,-.23,.15])
        t['densityBasis']['originBohr']=(np.array(s['densityBasis']['originBohr'])+delta).tolist()
        basis = [[l,[x,1.]] for l,row in enumerate(neo['PB4D']) for x in row]
        def mol(x):
            return gto.M(atom=[('H',x)],unit='Bohr',basis={'H':basis},spin=1,verbose=0)
        overlap = gto.intor_cross('int1e_ovlp',mol(np.zeros(3)),mol(delta))
        expected = np.sum(overlap*np.array(s['densityAO']))**2
        self.assertAlmostEqual(pcet['overlap_squared'](s,t),expected,places=11)


if __name__=='__main__':
    unittest.main(verbosity=2)
