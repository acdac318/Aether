"""Ordered H/D bra derivatives and current-geometry clamped orbital projections."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf


root = Path(__file__).resolve().parents[1]
geom = runpy.run_path(str(root/'bridge/neo_geometry.py'))


@unittest.skipUnless(sys.platform == 'win32' and __version__ == '2.15.1', 'qualified PySCF driver')
class NEOForceReuse(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)
        self.env = patch.dict(os.environ, AETHER_NEO_POINT_REUSE='on',
                              AETHER_SMALL_IP='on', AETHER_HF_GRADIENT='auto')
        self.env.start()
        self.addCleanup(self.env.stop)
        self.mol = gto.M(atom='H .91 .2 0; O -.03 .1 0; H -.26 .97 -.05',
                        basis='6-31g', verbose=0, max_memory=768)
        self.mf = geom['_clamped_solver'](self.mol, {'kind':'NEO-HF'})

    def test_ordered_bra_is_preserved(self):
        m = self.mol
        g = self.mf.nuc_grad_method()
        # Asymmetric entries distinguish the individual bra contributions
        # from the symmetric hcore derivative used for the electronic row.
        de = np.random.default_rng(258).normal(size=(m.nao,m.nao))
        rows = {}
        trial = geom['_point_trial'](g, [2,0], de, rows)
        self.assertIsNot(trial,g)
        stock = g.hcore_generator(m)
        selected = trial.hcore_generator(m)
        for i in [2,1,0]:
            np.testing.assert_array_equal(selected(i),stock(i))
            if i == 1:
                self.assertNotIn(i,rows)
                continue
            with m.with_rinv_origin(m.atom_coord(i)):
                v = m.intor('int1e_iprinv',comp=3)
            ref = geom['_rows'](m,-2*np.einsum('xij,ij->xi',v,de))
            np.testing.assert_array_equal(rows[i],ref)
        self.assertNotIn('hcore_generator',vars(g))
        self.assertNotIn('intor',vars(m))

    def test_translation_and_fallback(self):
        self.mf.kernel()
        self.assertTrue(self.mf.converged)
        g = self.mf.nuc_grad_method()
        rows = {}
        de = self.mf.make_rdm1()
        make = geom['_point_trial']
        trial = make(g,[0,2],de,rows)
        partial = geom['jobs']['_translation_gradient']
        ref = partial(g,{},neo_point=True)
        self.assertIsNotNone(ref)
        self.assertFalse(rows)
        np.testing.assert_array_equal(partial(trial,{},neo_point=True),ref)
        self.assertEqual(set(rows),{0,2})
        def ordinary(sites=(0,2)):
            self.assertIs(make(g,sites,de,{}),g)
        ordinary([0])
        with self.mol.with_rinv_zeta(1.5):
            ordinary()
        with patch.object(g,'get_hcore',g.get_hcore):
            ordinary()
        with patch.dict(os.environ,AETHER_NEO_POINT_REUSE='off'):
            ordinary()
        with patch.dict(os.environ,AETHER_HF_GRADIENT='full'):
            empty = {}
            self.assertIsNone(partial(make(g,[0,2],de,empty),{},neo_point=True))
            self.assertFalse(empty)

    def test_displaced_polarized_projection(self):
        m = gto.M(atom=self.mol.atom, basis='cc-pvdz', verbose=0, max_memory=768)
        self.assertGreater(m.nao,16)
        mf = scf.RHF(m)
        mf.chkfile = None
        mf.kernel()
        self.assertTrue(mf.converged)
        occ = mf.mo_coeff[:,mf.mo_occ>0]
        x = m.atom_coords()
        for sign in (1.,-1.):
            pos = x.copy()
            pos[0,1] += sign*.04
            trial = m.set_geom_(pos,unit='Bohr',inplace=False)
            rows = []
            nested = geom['neo']['_nested_solver']
            for flag in ('off','on'):
                with patch.dict(os.environ,AETHER_NEO_FIXED_SCF=flag), \
                        patch.dict(geom['neo'], _nested_solver=unittest.mock.Mock(wraps=nested)):
                    out = geom['_projected_reference'](trial,dict(kind='NEO-HF'),occ,dict(clampedCycles=0))
                    self.assertIsNotNone(out)
                    self.assertEqual(geom['neo']['_nested_solver'].call_count,int(flag=='on'))
                    rows.append(out)
                for key in ('get_veff','get_ovlp','DIIS','check_linear_dependency'):
                    self.assertNotIn(key,vars(out))
            a,b = rows
            self.assertEqual(a.cycles,b.cycles)
            self.assertEqual(a.e_tot,b.e_tot)
            np.testing.assert_array_equal(a.make_rdm1(),b.make_rdm1())
            np.testing.assert_array_equal(a._eri,b._eri)
            np.testing.assert_array_equal(a.mo_energy,b.mo_energy)


if __name__ == '__main__':
    unittest.main()
