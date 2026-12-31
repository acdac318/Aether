"""Opt-in periodic relaxation contract. Quadratic fixtures, no PySCF workers."""
import json
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch


root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
optimize=runpy.run_path(str(root/'bridge/periodic_gradient.py'))['optimize']
example=json.loads((root/'examples/periodic-opt.json').read_text(encoding='utf8'))


def job(**options):
    return {**example,'optimization':{**example['optimization'],**options}}


class TrialTests(unittest.TestCase):
    def test_no_silent_conversion_of_bad_settings(self):
        for bad in (0,1,None,'false',[],{}):
            with self.subTest(bad=bad),self.assertRaisesRegex(ValueError,'trialIsotopeOnly'):
                neo['validate'](job(trialIsotopeOnly=bad))
        for changes in [dict(epc='epc17-2'),dict(device='opencl'),dict(angular={'p':[6]}),
                        dict(electronicSolver='dc'),dict(bands={**example['bands'],'mesh':[2,1,1]}),
                        dict(optimization=job(trialIsotopeOnly=True,maxSteps=3)['optimization'])]:
            with self.subTest(changes=changes),self.assertRaisesRegex(ValueError,'trialIsotopeOnly'):
                neo['validate']({**job(trialIsotopeOnly=True),**changes})

    def relaxed(self,spec,corrupt=None):
        p,b=neo['validate'](spec)
        self.calls=[]
        def solve(q,cell,start,*,trial_isotope=None):
            self.assertIsNone(q['optimization'])
            self.assertTrue(q['gradient'])
            self.assertEqual(q['toleranceHa'],spec['toleranceHa'])
            self.assertEqual(cell['atoms'],q['bands']['atoms'])
            z=cell['atoms'][1]['z']
            self.calls.append((trial_isotope,z,start))
            def well(offset):
                d=z-offset
                return dict(energyHa=.5*d*d,gradientHaBohr=[[0.,0.,-d],[0.,0.,d]])
            result=dict(H=well(1.2),D=well(1.4),clamped=well(1.1),converged=True,warnings=[])
            if trial_isotope:return {trial_isotope:result[trial_isotope]}
            if corrupt:corrupt(result)
            return result
        return optimize(p,b,solve,1.)

    def test_selected_trials_and_full_paired_final(self):
        for iso in ('H','D'):
            baseline=self.relaxed(job(isotope=iso))
            self.assertTrue(all(c[0] is None for c in self.calls))
            self.assertNotIn('trialIsotopeOnly',baseline['geometry'])
            fast=self.relaxed(job(isotope=iso,trialIsotopeOnly=True))
            self.assertTrue(fast['geometry']['pairedFinalCheck'])
            self.assertTrue(fast['geometry']['converged'])
            self.assertEqual(fast['geometry']['evaluations'],baseline['geometry']['evaluations'])
            for key in ('clamped','H','D'):self.assertEqual(fast[key],baseline[key])
            self.assertGreater(len(self.calls),2)
            self.assertTrue(all(c[0]==iso for c in self.calls[:-1]))
            self.assertIsNone(self.calls[-1][0])
            self.assertEqual(self.calls[-1][1],self.calls[-2][1])
            self.assertEqual(len(set(c[2] for c in self.calls)),1)
        self.relaxed(job(trialIsotopeOnly=False,maxSteps=1))
        self.assertTrue(all(c[0] is None for c in self.calls))

    def test_rejected_line_search_rechecks_returned_point(self):
        def failed_search(fun,x0,**kwargs):
            fun(x0)
            fun(x0+1.)
            return SimpleNamespace(x=x0,nit=0,message='line search failed')
        with patch('scipy.optimize.minimize',failed_search):
            r=self.relaxed(job(trialIsotopeOnly=True))
        self.assertEqual([c[0] for c in self.calls],['H','H','H',None])
        self.assertEqual(self.calls[-1][1],self.calls[0][1])
        self.assertFalse(r['geometry']['converged'])
        self.assertIn('not converged',r['warnings'][0])

    def test_fail_closed_on_incomplete_pair_or_drift(self):
        for corrupt in (lambda r:r.pop('D'),lambda r:r.update(converged=False),
                        lambda r:r['H'].update(energyHa=1.),
                        lambda r:r['H']['gradientHaBohr'][0].__setitem__(1,1e-8),
                        lambda r:r['clamped'].update(energyHa=float('nan'))):
            with self.assertRaisesRegex(ValueError,'final paired'):
                self.relaxed(job(trialIsotopeOnly=True),corrupt)


if __name__=='__main__':unittest.main()
