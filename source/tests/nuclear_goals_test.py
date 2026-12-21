"""End-to-end goal and independent numerical controls. No downloads."""
from pathlib import Path
import json
import math
import runpy
import tempfile
import unittest

import numpy as np
from scipy.linalg import expm

ROOT=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(ROOT/'bridge'/'study_api.py'))
pulse=api['module']('isotope_pulse')
open_system=api['module']('observation_open')
goals=api['module']('research_goals')


def sample(suffix):
    return json.loads((ROOT/'examples'/('hd-'+suffix+'.json')).read_bytes())


class NuclearQuestions(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.s=api['Study']('Nuclear observables',t.name)

    def test_distinct_methods(self):
        for title,action in [('H/D静的エネルギー差','isotopes'),('H/D band gap shift','periodic'),
                             ('PCET 速度論的同位体効果','kie'),('PCET rate constants','pcet'),
                             ('プロトンのトンネル作用','action'),('プロトントンネル分裂','splitting'),
                             ('計算する電子・核の線形応答','excitation'),('Lindblad final populations','open'),
                             ('重水素の赤外光パルス後の振動励起確率','pulse')]:
            self.assertEqual(goals['classify'](title),action)
        for title in ['H/D vibrational free energy','光吸収の実測値','H/D optical band gap',
                      'tunneling action and splitting','real-time tunnelling rate',
                      'Lindblad dephasing lifetime','PCET solvent parameter','H/D NEO-TDDFT excitation energy',
                      'H/D nuclear kinetic energy','H/D electronic pulse vibrational population']:
            self.assertIsNone(goals['classify'](title),title)

    def test_no_execution_on_conflict(self):
        q=sample('spectrum')
        q['job']['epc']='epc17-2'
        self.assertEqual(self.s.solve(q,max_new=2)['state'],'needs-input')
        q=sample('pulse')
        q['job']['massesU']['H']=2
        self.assertEqual(self.s.solve(q,max_new=2)['state'],'needs-input')
        q=sample('splitting')
        q['job']['fluctuations']=False
        self.assertEqual(self.s.solve(q,max_new=2)['state'],'needs-input')
        self.assertFalse(list(self.s.monitor()))

    def test_preview(self):
        for suffix in ('pulse','spectrum','splitting'):
            req=sample(suffix)
            result=self.s.solve(dict(req,proposal='energy'))
            self.assertEqual(result['state'],'preview',result)
            self.assertTrue(result['corrected'])
            self.assertEqual(result['action'],suffix)
        self.assertFalse(list(self.s.monitor()))

    def test_spectral_boundary(self):
        def row(e):
            states=[dict(root=i+1,excitationEV=x,residualHa=1.e-12,oscillatorStrength=f,protonMetric=.9)
                    for i,(x,f) in enumerate(zip(e,[1,2,1]))]
            return dict(id='x',digest='digest',metrics={},result=dict(states=states,residualHa=1.e-12,responseSolver='direct'))
        rows=dict(H=row([.4,.55,.8]),D=row([.3,.45,.8]))
        for window in [[.1,.9],[.3,.7],[.1,.2]]:
            self.assertEqual(goals['spectral_shift'](rows,window)['status'],'withheld')
        out=goals['spectral_shift'](rows,[.1,.7])
        self.assertAlmostEqual(out['value'],-.1,places=13)

    def test_open_population(self):
        req=dict(goal='Lindblad excited population',proposal='splitting',job=dict(engine='open',
            model=dict(hamiltonian=[[0.,0.],[0.,.12]],initial=dict(state=1),dt=.07,duration=5,stride=3,
                       jumps=[{'from':1,'to':0,'name':'loss','rate':.2}])))
        r=self.s.solve(req,max_new=1)
        self.assertEqual(r['state'],'complete',r)
        self.assertTrue(r['corrected'])
        self.assertAlmostEqual(r['measurement']['populations'][1],math.exp(-1),places=11)
        replay=self.s.solve(req,max_new=1)
        self.assertTrue(replay['results']['calculation']['reused'])
        self.assertEqual(r['measurement']['digest'],replay['measurement']['digest'])

    def test_batch_propagator(self):
        rng=np.random.default_rng(224)
        for n in [3,7,12]:
            x=rng.normal(size=(4,n,n))+1j*rng.normal(size=(4,n,n))
            x=x+x.conj().transpose(0,2,1)
            h,mu=x[0],x[1:]
            def field(t):return np.array([1.,math.sin(t),0.])
            times=[0.,.02,.03,.05]
            for half in (False,True):
                rotations=open_system['_rotations'](times,.02,1e-12,field,True,h,mu,half,None)
                for (u,dt,_),a,b in zip(rotations,times,times[1:]):
                    ham=h-open_system['DEBYE']*np.einsum('i,ijk->jk',field((a+b)/2),mu)
                    ref=expm(-1j*dt*ham/(open_system['HBAR']*(2 if half else 1)))
                    np.testing.assert_allclose(u,ref,atol=1e-13,rtol=0)

    def test_quadratic_surface_and_dark(self):
        q=sample('pulse')['job']
        q.update(dtFs=.05,durationFs=4,grid=1024,levels=5)
        q['pulse'].update(amplitude=0.,center=2,fwhm=1.5)
        settings=pulse['scan'](q)
        radii=[p['input']['atoms'][1]['z'] for p in settings]
        table=[[r,-20+.8*(r-1.2)**2,3*r] for r in radii]
        r=pulse['compute'](dict(settings=q,table=table))
        self.assertTrue(r['converged'],r['warnings'])
        h,d=r['H'],r['D']
        self.assertAlmostEqual(h['fundamentalCm']/d['fundamentalCm'],
                               math.sqrt(d['reducedMassU']/h['reducedMassU']),delta=3e-5)
        for isotope in (h,d):
            self.assertAlmostEqual(isotope['excitedFraction'],0.,places=12)
        with self.assertRaises(ValueError):
            pulse['compute'](dict(settings=q,table=table[::-1]))


if __name__=='__main__':
    unittest.main()
