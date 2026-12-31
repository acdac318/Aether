"""Fluoromethyl inversion, electronic stationarity and isotope spectra."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf

fixtures = runpy.run_path(str(Path(__file__).with_name('optimization_radical_modes_test.py')))
jobs = fixtures['jobs']
check = fixtures['checks']['_molecular_result']
select = jobs['_three_coordinate_radical']
pyramid = 'C .02 -.08 .08; F -.06 .01 1.4; H 1.01 .06 -.37; H -.93 .14 -.52'
plane = 'C .02 0 .015; F -.06 0 1.33; H .89 0 -.51; H -.92 0 -.53'


def sample(geometry):
    q = fixtures['sample']()
    q['atoms'] = [dict(el=e,x=float(x),y=float(y),z=float(z))
                  for e,x,y,z in (a.split() for a in geometry.split(';'))]
    for row in [q['pyscf']['masses'], *q['pyscf']['massSets']]:
        row.insert(0,0.)
    return q


qualified = unittest.skipUnless(sys.platform == 'win32' and __version__ == '2.15.1',
                                'qualified Windows UHF path')


class Fluoromethyl(unittest.TestCase):
    def setUp(self):
        flags = patch.dict(os.environ, AETHER_UHF_INVERSION='auto', AETHER_CLUSTER_HESSIAN='auto',
                           AETHER_INTERNAL_OPT='auto', AETHER_OPT_METRIC='auto', AETHER_OPT_SPECTRUM='auto',
                           AETHER_UHF_OPT='auto', AETHER_UHF_HYDRIDE='auto', AETHER_UHF_ENDPOINT='auto',
                           AETHER_SMALL_IP='auto', AETHER_PAIR_HESSIAN='auto')
        flags.start()
        self.addCleanup(flags.stop)

    def test_geometry_scope(self):
        for atom,valid in [(pyramid,True), (';'.join(reversed(pyramid.split(';'))),True),
                           (plane,False), (pyramid.replace('F','N'),False),
                           (pyramid.replace('1.4','2.4'),False)]:
            with self.subTest(atom=atom):
                mol = gto.M(atom=atom,spin=1,verbose=0)
                self.assertEqual(select(mol),valid)
                with patch.dict(os.environ,AETHER_UHF_INVERSION='off'):
                    self.assertFalse(select(mol))

    @qualified
    def test_modes_and_record(self):
        q = sample(pyramid)
        with lib.with_omp_threads(1):
            r = jobs['run'](q,verbose=0)
        self.assertFalse(check(q,r))
        self.assertNotIn('modeReview',r)
        self.assertGreater(min(r['frequencies']),0.)
        self.assertLess(r['massSeries']['variants'][0]['deltaZpeCm'],0.)
        b = r['execution']['uhfBranch']
        self.assertTrue(b['threeCoordinate'] and b['spectrumStationary'])
        self.assertLessEqual(b['spectrumResidual'],1.e-9)
        self.assertEqual(b['checked'],len(r['trajectory']))
        self.assertLessEqual(r['maxGradientHaBohr'],1.e-7)
        for name,bad in [('checked',1), ('acceptedForceMaxHaBohr',False),('spectrumResidual',1.01e-9),
                         ('minGapHa',1.e-6), ('minOccupiedOverlap',.91), ('maxSpinExcess',.101),
                         ('reviewSpin',True), ('analyticSpectrum',False)]:
            with self.subTest(name=name),patch.dict(b,{name:bad}):
                self.assertIn('three-coordinate',check(q,r))

    @qualified
    def test_planar_stationary_point(self):
        q = sample(plane)
        with lib.with_omp_threads(1):
            r = jobs['run'](q,verbose=0)
        self.assertFalse(check(q,r))
        self.assertFalse(r['execution'].get('uhfBranch',{}).get('threeCoordinate'))
        self.assertLessEqual(r['maxGradientHaBohr'],1.e-7)
        self.assertLess(min(r['frequencies']),0.)
        self.assertEqual(r['modeReview']['imaginaryCount'],1)
        self.assertEqual(r['modeReview']['lowestCm1'],min(r['frequencies']))
        for v in r['massSeries']['variants']:
            self.assertIsNone(v['deltaZpeCm'])
        for key,bad in [('imaginaryCount',True),('lowestCm1',1.),('reason','minimum')]:
            with self.subTest(key=key),patch.dict(r['modeReview'],{key:bad}):
                self.assertIn('imaginary',check(q,r))

    @qualified
    def test_full_hessian(self):
        with lib.with_omp_threads(1):
            m = gto.M(atom=pyramid,basis='6-31g',spin=1,verbose=0,max_memory=768)
            mf = scf.UHF(m)
            mf.max_cycle = 100
            mf.chkfile = None
            mf.kernel()
            self.assertTrue(mf.converged)
            h = mf.Hessian()
            args = (h,mf.mo_energy,mf.mo_coeff,mf.mo_occ)
            pair = jobs['_pair_partial_hessian']
            self.assertIsNone(pair(*args))
            self.assertIsNotNone(pair(*args,inversion=True))
            np.testing.assert_allclose(jobs['_vacuum_hessian'](h,inversion=True),
                                       mf.Hessian().kernel(),rtol=0,atol=5.e-11)


if __name__ == '__main__':
    unittest.main()
