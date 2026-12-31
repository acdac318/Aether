"""PCET limits that are difficult to resolve by Hermite quadrature or rate differences."""
import math
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy.constants import c, elementary_charge, hbar, k, physical_constants
from scipy.special import logsumexp

engine = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/isotope_pcet.py'))
pcet = engine['pcet_rate']
mass = physical_constants['proton mass'][0]
omega = 2*math.pi*c*100*3000
quantum = hbar*omega/elementary_charge
cfg = dict(donorCm=3000,acceptorCm=3000,temperature=298.15,levels=24,
           couplingEV=.001,lambdaEV=.5,deltaGEV=-.1,displacementA=.4)


class WeakChannels(unittest.TestCase):
    def test_resonant_transition_from_ground_to_sixteenth_level(self):
        # Analytic Poisson weight. At 10 K each adjacent acceptor costs
        # >39,000 kT in the Marcus exponent and each excited donor >430 kT.
        lam, distance, j = .001,.002,16
        spec = dict(cfg,lambdaEV=lam,temperature=10.,displacementA=distance,
                    deltaGEV=-j*quantum-lam)
        result = pcet(spec)['H']
        s = mass*omega*(distance*1e-10)**2/(2*hbar)
        kt = k*spec['temperature']/elementary_charge
        logpref = math.log(spec['couplingEV']**2*elementary_charge/hbar*math.sqrt(math.pi/(kt*lam)))
        exact = logpref-s+j*math.log(s)-math.lgamma(j+1)
        self.assertAlmostEqual(result['log10Rate'],exact/math.log(10),delta=1e-12)
        first = result['channels'][0]
        self.assertEqual((first['fromLevel'],first['toLevel']),(0,j))
        self.assertAlmostEqual(first['fraction'],1.,delta=1.e-14)

    def test_equal_frequency_symmetric_matrix_and_independent_finite_sum(self):
        logs = engine['_probability_logs']
        for d in (1.e-16,2.e-13,4.e-11):
            matrix = logs(72,mass,omega,omega,d)
            self.assertFalse(matrix.flags.writeable)
            np.testing.assert_array_equal(matrix,matrix.T)
            s = mass*omega*d*d/(2*hbar)
            for i,j in ((0,71),(1,24),(2,48),(4,12)):
                # Finite polynomial from oscillator creation operators.
                poly = math.fsum(math.comb(j,i-r)*(-s)**r/math.factorial(r) for r in range(i+1))
                exact = -s+(j-i)*math.log(s)+math.lgamma(i+1)-math.lgamma(j+1)+2*math.log(abs(poly))
                self.assertAlmostEqual(matrix[i,j],exact,delta=1e-12)

    def test_detailed_balance_and_reuse_across_temperatures(self):
        tables = engine['_harmonic_tables']
        tables.cache_clear()
        for t in (175.,260.,300.,600.,1110.):
            f = pcet(dict(cfg,acceptorCm=2500,temperature=t))
            b = pcet(dict(cfg,donorCm=2500,temperature=t,deltaGEV=-cfg['deltaGEV']))
            kt = k*t/elementary_charge
            for iso in ('H','D'):
                a = f[iso]
                expected = (-a['deltaG00EV']/kt +
                            math.log(-math.expm1(-2*a['donorZpeEV']/kt)) -
                            math.log(-math.expm1(-2*a['acceptorZpeEV']/kt)))
                actual = math.log(10)*(a['log10Rate']-b[iso]['log10Rate'])
                self.assertAlmostEqual(actual,expected,delta=5.e-13)
        self.assertEqual(tables.cache_info().misses,4)
        self.assertEqual(tables.cache_info().hits,16)

    def test_retained_and_omitted_population_for_identity_wells(self):
        # With coincident equal wells only the n=n' transitions remain.
        # All have the same activation energy. The rate fraction missing from
        # the first two levels is the corresponding geometric population.
        spec = dict(cfg,levels=2,temperature=170.,displacementA=0.)
        r = pcet(spec)
        for iso in ('H','D'):
            row = r[iso]
            x = 2*row['donorZpeEV']*elementary_charge/(k*spec['temperature'])
            exact = math.exp(-2*x)*math.expm1(-8*x)/math.expm1(-10*x)
            self.assertLess(exact,1e-15)
            self.assertAlmostEqual(row['truncationChange']/exact,1.,delta=3.e-14)
            self.assertGreaterEqual(row['missingOverlapWeight'],row['omittedPopulation'])

    def test_positive_log_sum_preserves_weak_channels(self):
        lse = engine['_logsum']
        v = np.array([[0.,-100.],[-math.inf,-math.inf]])
        self.assertEqual(lse(v),math.log1p(math.exp(-100)))
        self.assertEqual(lse(v[1:]),-math.inf)
        rng = np.random.default_rng(451)
        for length in (2,27,72):
            a = rng.normal(size=(length,length))*90
            for view in (a,a.T,a[::2,1::3]):
                self.assertAlmostEqual(lse(view),logsumexp(view),delta=2.e-13)


if __name__ == '__main__':
    unittest.main()
