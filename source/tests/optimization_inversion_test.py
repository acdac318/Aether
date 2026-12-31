"""Strict optfreq on nearly planar open-shell centres."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf

fixtures = runpy.run_path(str(Path(__file__).with_name('optimization_radical_modes_test.py')))
jobs = fixtures['jobs']
select = jobs['_three_coordinate_radical']


def methyl():
    atoms = [('C', .03, .01, 0), ('H', 1.13, -.01, 0),
             ('H', -.53, .87, 0), ('H', -.57, -.924, 0)]
    q = fixtures['sample']()
    q['atoms'] = [dict(el=e, x=x, y=y, z=z) for e,x,y,z in atoms]
    q['pyscf'].update(masses=[0.] + [1.007825032]*3, massSets=[[0.] + [2.014101778]*3])
    return q


class Inversion(unittest.TestCase):
    def setUp(self):
        flags = patch.dict(os.environ, AETHER_UHF_INVERSION='auto', AETHER_CLUSTER_HESSIAN='auto',
                           AETHER_INTERNAL_OPT='auto', AETHER_OPT_METRIC='auto', AETHER_OPT_SPECTRUM='auto',
                           AETHER_UHF_OPT='auto', AETHER_UHF_HYDRIDE='auto', AETHER_UHF_ENDPOINT='auto',
                           AETHER_SMALL_IP='auto', AETHER_PAIR_HESSIAN='auto')
        flags.start()
        self.addCleanup(flags.stop)

    def test_connectivity(self):
        good = [('N',(.01,.03,.07)), ('O',(.01,.02,1.28)), ('H',(.93,-.035,-.49)), ('H',(-.85,.16,-.5))]
        for rows in (good, good[::-1], good[1:]+good[:1]):
            self.assertTrue(select(gto.M(atom=rows,spin=1,verbose=0)))
        for atom,spin in [
                ('C 0 0 0; H 1 0 0; H -.5 .88 0; H -.5 -.88 0',3),
                ('C 0 0 0; H 1 0 0; H -.5 .88 0; H -4 -5 0',1),
                ('C 0 0 0; H 1 0 0; H -1 .01 0; H -.08 1 0',1),
                ('C 0 0 0; O 1.28 0 0; H -.6 .85 0; H -.6 -.85 0',2),
                ('N 0 0 0; O 1.28 0 0; H -.6 .85 0; H 1.76 -.80 .1',1)]:
            self.assertFalse(select(gto.M(atom=atom,spin=spin,verbose=0)))

    @unittest.skipUnless(sys.platform=='win32' and __version__=='2.15.1','qualified UHF')
    def test_scope_and_harmonic_modes(self):
        dispatch = fixtures['RadicalModes']().dispatch
        q = methyl()
        self.assertTrue(dispatch(q))
        with patch.dict(os.environ,AETHER_UHF_INVERSION='off'):
            self.assertFalse(dispatch(q))
        for change in [dict(guess='minao'),dict(convTol=1.e-9),dict(optGradientTol=3.e-7),
                       dict(numericalHessian=True),dict(stability='internal'),dict(damping=.2)]:
            self.assertFalse(dispatch(dict(q,pyscf={**q['pyscf'],**change})))
        with lib.with_omp_threads(1):
            r = jobs['run'](q,verbose=0)
        self.assertFalse(fixtures['checks']['_molecular_result'](q,r))
        ex = r['execution']
        b = ex['uhfBranch']
        self.assertTrue(b['threeCoordinate'] and b['spectrumStationary'])
        self.assertLessEqual(b['spectrumResidual'],1.e-9)
        self.assertEqual(ex['optimization']['coordinates'],'redundant-internal')
        self.assertEqual(b['checked'],ex['optimization']['accepted']+1)
        self.assertLessEqual(r['maxGradientHaBohr'],q['pyscf']['optGradientTol'])
        self.assertGreater(min(r['frequencies']),0.)
        self.assertLess(r['massSeries']['variants'][0]['deltaZpeCm'],0.)

    @unittest.skipUnless(sys.platform=='win32' and __version__=='2.15.1','qualified UHF')
    def test_unrestricted_hessian(self):
        for spin,atom in [(2,'H 1.01 .02 -.55; C .015 -.02 .01; O -.02 .01 1.34; H -.93 .37 -.46'),
                          (1,'N .01 .03 .07; O .01 .02 1.28; H .93 -.035 -.49; H -.85 .16 -.5')]:
            with self.subTest(spin=spin),lib.with_omp_threads(1):
                m=gto.M(atom=atom,basis='6-31g',spin=spin,verbose=0,max_memory=768)
                mf=scf.UHF(m)
                mf.max_cycle=100
                mf.chkfile=None
                mf.kernel()
                self.assertTrue(mf.converged)
                h=mf.Hessian()
                args=(h,mf.mo_energy,mf.mo_coeff,mf.mo_occ)
                pair=jobs['_pair_partial_hessian']
                self.assertIsNone(pair(*args))
                self.assertIsNotNone(pair(*args,inversion=True))
                with patch.dict(os.environ,AETHER_CLUSTER_HESSIAN='off'):
                    self.assertIsNone(pair(*args,inversion=True))
                np.testing.assert_allclose(jobs['_vacuum_hessian'](h,inversion=True),
                                           mf.Hessian().kernel(),rtol=0,atol=5.e-11)


if __name__=='__main__':
    unittest.main()
