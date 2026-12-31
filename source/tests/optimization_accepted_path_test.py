"""An extra discarded line-search probe must not change the SCF path."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy.optimize
from pyscf import lib

bridge = Path(__file__).resolve().parents[1]/'bridge'
jobs = runpy.run_path(str(bridge/'jobs.py'))


def case(radical):
    return dict(method='uhf' if radical else 'rhf', basis='sto-3g', task='opt',
                charge=0, multiplicity=2 if radical else 1, cores=1, memoryMB=768,
                atoms=[dict(el='N' if radical else 'O', x=0., y=0., z=0.),
                       dict(el='H', x=.99, y=.01, z=.04),
                       dict(el='H', x=-.28, y=.95, z=.01)],
                pyscf=dict(aetherSCF='auto', maxCycle=100, optSteps=90,
                           convTol=1.e-11, optGradientTol=1.e-5))


class RejectedProbe(unittest.TestCase):
    def exercise(self, radical):
        original = scipy.optimize.minimize
        ae = jobs['_molecular_scf']()
        solve = ae['solve']
        samples = []
        injected = []
        def watch(mf,dm,**kw):
            memory = kw['memory']
            origin = None if memory.last is None else memory.last[0].atom_coords().tolist()
            entries = [x.tolist() for x,_ in memory.history.entries]
            prior = None if dm is None else dm.tolist()
            solved, hist, r = solve(mf,dm,**kw)
            samples.append((mf.mol.atom_coords().tolist(),origin,entries,prior,
                            r.get('referenceOverlap'),r['energyHa'],r['cycles']))
            return solved,hist,r

        def probe(fun,x0,*a,**kw):
            def wrapped(x):
                if not injected and not np.array_equal(x,x0):
                    other = x0.copy()
                    other[5] += .012
                    fun(other)
                    injected.append(len(samples)-1)
                return fun(x)
            r = original(wrapped,x0,*a,**kw)
            r.nfev += len(injected)
            return r

        with patch.dict(os.environ,AETHER_PATH_METRIC='on',AETHER_DOUBLE_PATH='on'), \
                patch.dict(jobs['run'].__globals__,_molecular_scf=lambda:ae), \
                patch.dict(ae,solve=watch), lib.with_omp_threads(1):
            clean = jobs['run'](case(radical),verbose=0)
            expected = samples.copy()
            samples.clear()
            with patch.object(scipy.optimize,'minimize',probe):
                extra = jobs['run'](case(radical),verbose=0)
        self.assertEqual(len(injected),1)
        self.assertTrue(clean['optimizationConverged'] and extra['optimizationConverged'])
        self.assertEqual(extra['execution']['optimization']['rejected'],
                         clean['execution']['optimization']['rejected']+1)
        self.assertEqual(extra['execution']['scfCalls'],clean['execution']['scfCalls']+1)
        del samples[injected[0]]
        self.assertEqual(samples,expected)
        self.assertEqual(extra['energy'],clean['energy'])
        self.assertEqual(extra['maxGradientHaBohr'],clean['maxGradientHaBohr'])

    def test_closed_shell_predictors(self):
        self.exercise(False)

    def test_doublet_occupied_space(self):
        self.exercise(True)


if __name__=='__main__':
    unittest.main()
