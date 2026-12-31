"""NEO-HF point operators and projection use only the current geometry."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf, __version__

folder = Path(__file__).resolve().parents[1] / 'bridge'
geom = runpy.run_path(str(folder / 'neo_geometry.py'))
neo = geom['neo']


@unittest.skipUnless(__version__ == '2.15.1', 'Windows driver tested with PySCF 2.15.1')
class PointOperators(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)
        self.m = gto.M(atom='H .93 .06 .03; O .02 0 .02; H -.29 .92 -.08; '
                           'O 2.82 .08 -.04; H 3.36 .74 .37; H 3.49 -.65 -.28',
                       basis='sto-3g', verbose=0)

    def test_sites_moments_and_derivatives(self):
        cache = {}
        moments = {}
        xyz = self.m.atom_coords()
        for index,(k,iso) in enumerate([(5,'D'), (0,'H'), (2,'D'), (0,'H')]):
            xyz[0] += [.07, -.02, .01]
            xyz[3] += [-.04, .03, .09]
            mol = self.m.set_geom_(xyz, unit='Bohr', inplace=False)
            classical = [4,1,3]
            site = neo['nucleus'](mol,k,iso,classical,templates=cache,
                                   compact=True,point_batch=True)
            direct = neo['nucleus'](mol,k,iso,classical,compact=True)
            self.assertEqual(set(site['_points']),set(range(mol.natm)) - {k})
            np.testing.assert_allclose(site['h'],direct['h'],atol=2e-13,rtol=0.)
            p = site['mol']
            gradients = p.intor('int1e_grids_ip',grids=xyz[classical])
            for j,v in site['_points'].items():
                with p.with_rinv_origin(xyz[j]):
                    np.testing.assert_allclose(v,p.intor_symmetric('int1e_rinv'),atol=2e-14,rtol=0.)
                    if j in classical:
                        np.testing.assert_allclose(gradients[:,classical.index(j)],
                            p.intor('int1e_iprinv',comp=3),atol=2e-14,rtol=0.)
            if iso in moments:
                self.assertIs(moments[iso],site['_moments'])
            moments[iso] = site['_moments']
            for r,expected in zip(site['_moments'],neo['_local_moments'](direct)):
                np.testing.assert_allclose(r,expected,atol=1.e-14,rtol=0.)
            u = np.random.default_rng(index).normal(size=p.nao)
            dm = np.outer(u,u)/(u@site['s']@u)
            a,b = [neo['observables'](entry,dm,pending=[]) for entry in (site,direct)]
            for key in ('centroidA','rmsA','covarianceA2','offsetA'):
                np.testing.assert_allclose(a[key],b[key],atol=2.e-14,rtol=0.)
        self.assertIsNot(moments['H'],moments['D'])

    def test_dispatch(self):
        spec = dict(kind='NEO-HF',neoOptimize=True)
        choose = neo['_point_batch']
        with patch.dict(os.environ,AETHER_NEO_POINT_BATCH='auto'):
            self.assertEqual(choose(self.m,spec,[5,0,2]),sys.platform=='win32')
            self.assertFalse(choose(self.m,spec,[0]))
            large = gto.M(atom=self.m.atom,basis='6-31g',verbose=0)
            self.assertFalse(choose(large,spec,[0,2]))
            for kw in (dict(neoOptimize=False),dict(kind='NEO-DFT'),dict(nuclearBasis={})):
                self.assertFalse(choose(self.m,dict(spec,**kw),[0,2]))
        with patch.dict(os.environ,AETHER_NEO_POINT_BATCH='off'):
            self.assertFalse(choose(self.m,spec,[0,2]))

    @unittest.skipUnless(sys.platform=='win32','Windows projected solve')
    def test_projection_matches_unmodified_s8(self):
        mf = scf.RHF(self.m)
        mf.chkfile = None
        mf.kernel()
        occ = mf.mo_coeff[:,mf.mo_occ>0]
        xyz = self.m.atom_coords()
        xyz[3,1] += .04
        m = self.m.set_geom_(xyz,unit='Bohr',inplace=False)
        solves = []
        for flag in ('off','on'):
            with patch.dict(os.environ,AETHER_NEO_FIXED_SCF=flag):
                trial = geom['_projected_reference'](m,dict(kind='NEO-HF'),occ,dict(clampedCycles=0))
            self.assertIsNotNone(trial)
            for key in ('get_ovlp','get_veff','DIIS','check_linear_dependency'):
                self.assertNotIn(key,vars(trial))
            solves.append(trial)
        a,b = solves
        self.assertEqual(a.cycles,b.cycles)
        self.assertEqual(a.e_tot,b.e_tot)
        np.testing.assert_array_equal(a._eri,b._eri)
        np.testing.assert_array_equal(a.mo_energy,b.mo_energy)
        np.testing.assert_array_equal(a.make_rdm1(),b.make_rdm1())


if __name__=='__main__':
    unittest.main()
