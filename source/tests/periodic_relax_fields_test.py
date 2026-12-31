"""SCF transport along a fixed-cell nuclear geometry optimization."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(ROOT/'bridge/periodic_neo.py'))
states = ('clamped', 'H', 'D')


def job():
    return dict(kind='periodicNEO', sites=[2], cores=1, gradient=True,
                toleranceHa=1.e-9, fftMesh=[55]*3, maxCycles=80, memoryMB=1536,
                symmetry='time-reversal', exponents=[2,4,8,16,32,64,128],
                bands=dict(mesh=[1]*3, basis='gth-szv', precision=1.e-5,
                           atoms=[dict(el='Li', x=0., y=0., z=0.),
                                  dict(el='H', x=2.065, y=.03, z=-.025)],
                           cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]]),
                optimization=dict(isotope='H', atoms=[1,2], tolerance=1.e-6,
                                  maxSteps=9, initialMetric='inversion'))


class RelaxFields(unittest.TestCase):
    def test_bounded_affine_fit(self):
        fit = neo['_local_diis']
        a = np.diag([1.,0.,0.])[None]
        b = np.diag([0.,1.,0.])[None]
        c = np.diag([0.,0.,1.])[None]
        self.assertIsNone(fit([a,b,c], [a,a,a]))
        self.assertIsNone(fit([a,b,c], [a+c,b+c,c]))
        # The affine solution is the average. A very large Fock
        # displacement must still veto that extrapolation.
        np.testing.assert_allclose(fit([a,b,c], [a,b,-a-b]), (a+b+c)/3, atol=1.e-15)
        self.assertIsNone(fit([a*100,b,c], [a,b,-a-b]))

    def test_private_scope(self):
        ns = neo['calculate'].__globals__
        def inspect(p,b,solve,bohr):
            return getattr(solve,'keywords',{}).get('relax_fields')
        def load(name):
            return dict(neo['_gamma_module'](name),optimize=inspect) if name=='periodic_gradient.py' else neo['_gamma_module'](name)
        with patch.dict(ns,_gamma_module=load), patch.dict(os.environ,AETHER_RELAX_FIELDS='auto'):
            first=ns['calculate'](job())
            self.assertEqual(first,{})
            self.assertIsNot(first,ns['calculate'](job()))
            for change in [dict(radialMode='dense'),dict(toleranceHa=1.e-11),
                           dict(maxCycles=25),dict(gammaKernel='reference')]:
                self.assertIsNone(ns['calculate'](dict(job(),**change)))
            q=job()
            q['optimization']['trialIsotopeOnly']=True
            self.assertIsNone(ns['calculate'](q))
            with patch.dict(os.environ,AETHER_RELAX_FIELDS='off'):
                self.assertIsNone(ns['calculate'](job()))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'), 'Periodic solver')
    @patch.dict(os.environ,AETHER_RELAX_FIELDS='auto',AETHER_GAMMA_RFFT='auto',
                AETHER_REAL_GRADIENT='auto',AETHER_PROJECTED_FORCE='auto')
    def test_transport_and_forced_cold_recovery(self):
        ns=neo['calculate'].__globals__
        with patch.dict(os.environ,AETHER_RELAX_FIELDS='off'):
            ref=ns['calculate'](job())
        fast=ns['calculate'](job())
        self.assertTrue(fast['geometry']['converged'])
        self.assertLess(sum(fast['geometry']['scfCycles'].values()),
                        sum(ref['geometry']['scfCycles'].values()))
        for k in states:
            self.assertTrue(fast[k]['transportedStart'])
            self.assertLessEqual(fast[k]['trace'][-1]['residualHa'],1.e-10)
            self.assertLess(abs(ref[k]['energyHa']-fast[k]['energyHa']),1.e-11)
            np.testing.assert_allclose(ref[k]['gradientHaBohr'], fast[k]['gradientHaBohr'],
                                       rtol=0, atol=1.e-10)
        def reject(previous,x,h,edge,*,base):
            # A stale operator must fail before a derivative is appended.
            return base+np.eye(h.shape[-1])
        with patch.dict(ns,_strain_guess=reject):
            cold=ns['calculate'](job())
        self.assertEqual(cold['geometry']['evaluations'],ref['geometry']['evaluations'])
        for k in states:
            self.assertEqual(cold[k]['trace'],ref[k]['trace'])
            self.assertEqual(cold[k]['gradientHaBohr'],ref[k]['gradientHaBohr'])
        self.assertEqual(cold['clamped']['relaxDiscardedCycles'],1)
        self.assertEqual(cold['geometry']['scfCycles']['clamped'],
                         ref['geometry']['scfCycles']['clamped']+ref['geometry']['geometrySolves']-1)


if __name__=='__main__':
    unittest.main()
