"""Exact local UHF reuse, MP2 spin blocks and charged initial guesses."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib, mp, scf
from pyscf.ao2mo import incore

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/jobs.py'))


class OpenShellJobs(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)

    def test_commutators_and_fallback(self):
        rng = np.random.default_rng(152)
        for spin in (False, True):
            c = rng.normal(size=(8, 7))
            s = rng.normal(size=(8, 8))
            fast = jobs['_small_cdiis_type']()(Corth=c)
            ref = scf.diis.CDIIS(Corth=c)
            shape = (2, 8, 8) if spin else (8, 8)
            for _ in range(5):
                d, f = rng.normal(size=(2, *shape))
                np.testing.assert_allclose(fast.update(s, d, f), ref.update(s, d, f),
                                           rtol=2.e-13, atol=2.e-13)
            # An alternate BLAS result must permanently select the native route.
            probe = jobs['_small_cdiis_type']()(Corth=c)
            err = scf.diis.get_err_vec(s, d, f, c)
            with patch.object(scf.diis, 'get_err_vec', side_effect=[err+1., err]) as fn:
                probe.update(s, d, f)
                self.assertTrue(probe._fallback)
                probe.update(s, d, f)
                self.assertEqual(fn.call_count, 2)

    @unittest.skipUnless(pyscf.__version__ == '2.15.1', 'version-specific fast paths')
    def test_charged_minao(self):
        seed = jobs['_molecular_scf']()['_indexed_minao']
        for el, charge in [('O', -1), ('N', 1)]:
            mol = gto.M(atom=f'{el} 0 0 0; {el} 0 0 1.2', basis='6-31g',
                        spin=1, charge=charge, verbose=0)
            mf = scf.UHF(mol)
            np.testing.assert_array_equal(seed(mf), mf.get_init_guess(key='minao'))

    @unittest.skipUnless(pyscf.__version__ == '2.15.1', 'version-specific UMP2 transform')
    def test_half_transform_spin_blocks_and_amplitudes(self):
        mol = gto.M(atom='O 0 0 0; H 0 0 .97', basis='6-31g', spin=1, verbose=0)
        mol.incore_anyway = True
        mf = scf.UHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1.e-11
        mf.kernel()
        self.assertTrue(mf.converged)
        for frozen in (0, 1):
            ref = mp.ump2.UMP2(mf, frozen=frozen)
            exact = ref.ao2mo()
            solver = mp.ump2.UMP2(mf, frozen=frozen)
            with patch.object(incore, 'half_e1', wraps=incore.half_e1) as half:
                shared = jobs['_ump2_eris'](solver)
                self.assertEqual(half.call_count, 2)
            for name in ('ovov', 'ovOV', 'OVOV'):
                np.testing.assert_array_equal(getattr(exact, name), getattr(shared, name))
            ref.kernel(eris=exact, with_t2=True)
            solver.kernel(eris=shared, with_t2=True)
            self.assertEqual(ref.e_corr_ss, solver.e_corr_ss)
            self.assertEqual(ref.e_corr_os, solver.e_corr_os)
            for a,b in zip(ref.t2, solver.t2):
                np.testing.assert_array_equal(a,b)
            with patch.object(solver, 'ao2mo', wraps=solver.ao2mo):
                self.assertIsNone(jobs['_ump2_eris'](solver))
            with patch.object(mf, '_eri', None):
                self.assertIsNone(jobs['_ump2_eris'](solver))
            with patch.object(mf, '_eri', mf._eri.astype(np.float32)):
                self.assertIsNone(jobs['_ump2_eris'](solver))


if __name__ == '__main__':
    unittest.main()
