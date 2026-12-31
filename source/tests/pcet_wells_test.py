"""Thermal PCET channel arithmetic and reusable proton wells."""
import json
import math
import runpy
import unittest
from pathlib import Path

import numpy as np
from scipy.constants import c, hbar, elementary_charge, physical_constants, k
from scipy.special import logsumexp

root = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(root/'bridge/isotope_pcet.py'))
rate = api['pcet_rate']
cfg = json.loads((root/'examples/pcet-anharmonic.json').read_bytes())['pcet']
pot = cfg['protonPotential']
base = json.loads((root/'examples/pcet-series.json').read_bytes())['configurations'][0]
mass = physical_constants['proton mass'][0]


class PairedWells(unittest.TestCase):
    def test_ground_to_even_at_resonance(self):
        a,b = (2*math.pi*c*100*q for q in (3000.,2999.))
        r = (a-b)/(a+b)
        j = 16
        lam = .001
        kT = k*10/elementary_charge
        dg = -(hbar/elementary_charge)*((j+.5)*b-.5*a) - lam
        result = rate(dict(base, temperature=10., acceptorCm=2999., displacementA=0.,
                           deltaGEV=dg, lambdaEV=lam))
        # Squeezed ground state, central binomial coefficient.
        prob = math.sqrt(1-r*r)*math.comb(j,j//2)*(r/2)**j
        pref = elementary_charge/hbar*base['couplingEV']**2*math.sqrt(math.pi/(lam*kT))
        row = result['H']
        self.assertAlmostEqual(row['log10Rate'], math.log10(pref*prob), delta=2.e-11)
        self.assertEqual((row['channels'][0]['fromLevel'],row['channels'][0]['toLevel']), (0,j))

    def test_weak_even_transitions(self):
        logs = api['_probability_logs']
        for f in (2999., 2999.999, 2975., 2950., 2900., 2000., 1500., 750.):
            r = (3000-f)/(3000+f)
            x = logs(72,mass,3000.,f,0.)
            self.assertFalse(x.flags.writeable)
            np.testing.assert_array_equal(x,x.T)
            np.testing.assert_array_equal(x,logs(72,mass,f,3000.,0.))
            self.assertTrue(np.all(np.isneginf(x[::2,1::2])))
            for n in (0,2,16,32,70):
                exact = .5*math.log1p(-r*r)+math.log(math.comb(n,n//2))+n*math.log(.5*r)
                self.assertAlmostEqual(x[0,n],exact,delta=1.e-12)
            # At 4:1 even the eighth row has mass beyond level 71.
            # Compare the finite sum itself against explicit coefficients.
            from decimal import Decimal, localcontext
            with localcontext() as ctx:
                ctx.prec = 60
                rho = (Decimal(3000)-Decimal(f))/(Decimal(3000)+Decimal(f))
                t = (1-rho*rho).sqrt()
                fact = [Decimal(math.factorial(n)) for n in range(72)]
                def prob(i,j):
                    amp = sum((rho/2)**((i-u)//2)*(-rho/2)**((j-u)//2)*t**u /
                              (fact[(i-u)//2]*fact[(j-u)//2]*fact[u])
                              for u in range(i%2,min(i,j)+1,2))
                    return t*fact[i]*fact[j]*amp**2
                expected = [float(sum(prob(i,j) for j in range(i%2,72,2))) for i in range(8)]
            np.testing.assert_allclose(np.exp(x[:8]).sum(axis=1),expected,rtol=0.,atol=3e-14)

    def test_reversed_partner_and_cache_keys(self):
        states = api['_well_states']
        states.cache_clear()
        api['_proton_spectrum'].cache_clear()
        f = rate(cfg)
        self.assertEqual(states.cache_info().misses,4)
        rev = dict(pot, donorEV=pot['acceptorEV'], acceptorEV=pot['donorEV'])
        r = rate(dict(cfg,protonPotential=rev,deltaGEV=-cfg['deltaGEV']))
        self.assertEqual(states.cache_info().misses,4)
        self.assertEqual(states.cache_info().hits,4)
        for iso in ('H','D'):
            self.assertEqual(f[iso]['donorLevelsEV'],r[iso]['acceptorLevelsEV'])
        api['_well_states'](tuple(pot['positionA']),tuple(pot['donorEV']),128,24,mass)
        self.assertEqual(states.cache_info().misses,5)
        data = states(tuple(pot['positionA']),tuple(pot['donorEV']),128,24,mass)
        for e,u,n in data[0]:
            self.assertFalse(e.flags.writeable or u.flags.writeable)
            self.assertEqual(u.shape,(n-1,24))
            self.assertIsNone(u.base)

    def test_reflected_and_identical(self):
        x = np.arange(-32,33)/32
        a = (5*(x+.125)**2+2*(x+.125)**4).tolist()
        for b in (a,a[::-1]):
            p = dict(positionA=x.tolist(),donorEV=a,acceptorEV=b,intervals=128)
            r = rate(dict(cfg,protonPotential=p))
            for iso in ('H','D'):
                z = r[iso]
                self.assertEqual(z['donorLevelsEV'],z['acceptorLevelsEV'])
                if a == b:
                    self.assertTrue(all(t['fromLevel']==t['toLevel'] for t in z['channels']))
                    self.assertEqual(z['overlap00Squared'],1.)
                else:
                    self.assertLess(z['overlap00Squared'],1.)
                    self.assertAlmostEqual(sum(z['minimaA']),0.,places=12)

    def test_summary_retains_all_decisions(self):
        for p in (cfg,base,dict(base,levels=2,temperature=1800.),dict(cfg,temperature=500.)):
            out = rate(p)
            for iso in ('H','D'):
                del out[iso]['channels'],out[iso]['listedFraction']
            self.assertEqual(rate(p,summary_only=True),out)

    def test_tail_once(self):
        rng = np.random.default_rng(219)
        for n in (2,14,32,64):
            x = rng.normal(size=(n+8,n+8))*3.
            retained = logsumexp(x[:n,:n])
            z = x.copy()
            z[:n,:n] = -np.inf
            ref = math.exp(logsumexp(z)-logsumexp(x))
            self.assertAlmostEqual(api['_truncation'](x,n,retained),ref,delta=5.e-15)


if __name__=='__main__':
    unittest.main()
