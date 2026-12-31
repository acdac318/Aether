"""Small UHF stability, mode selection and fallback checks."""
import json
import runpy
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf
from pyscf.soscf.newton_ah import gen_g_hop_uhf

a = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/aether_scf.py'))


def make(xyz='O 0 0 0;O 0 0 1.207', spin=2, charge=0, basis='sto-3g'):
    mol = gto.M(atom=xyz, basis=basis, spin=spin, charge=charge, verbose=0, max_memory=512)
    mf = scf.UHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1e-10
    mf.max_cycle = 100
    return mf


class Curvature(unittest.TestCase):
    def test_full_matrix(self):
        for mf in (make(), make('O 0 0 0;H 0 0 .97', 1, basis='6-31g'),
                   make('N 0 0 0;N 0 0 1.098', 1, 1)):
            mf, _, r = a['solve'](mf, mode='verify')
            self.assertTrue(r['converged'])
            fast = a['packed_uhf'](mf)
            mat, _ = a['_orbital_hessian'](fast, mf.mo_coeff, mf.mo_occ, mf.get_fock())
            g, action, _ = gen_g_hop_uhf(mf, mf.mo_coeff, mf.mo_occ)
            exact = np.stack([action(x) for x in np.eye(g.size)], axis=1)
            np.testing.assert_allclose(mat, exact, atol=2e-12, rtol=0)
            self.assertAlmostEqual(r['lowestInternalCurvatureHa'], np.linalg.eigvalsh(2*exact)[0], places=11)
            self.assertEqual(r['internalStable'], mf.stability(return_status=True)[2])
            self.assertEqual(len(r['branches']), 1)
            self.assertNotIn('instabilitySearch', r)

    def test_lower_branch(self):
        parent = make()
        mf, _, r = a['solve'](parent, mode='search')
        self.assertTrue(r['instabilitySearch']['verified'])
        self.assertTrue(r['instabilitySearch']['selected'])
        self.assertTrue(r['internalStable'])
        self.assertTrue(mf.stability(return_status=True)[2])
        self.assertLess(abs(r['spinSquare']-2), .1)
        self.assertLess(r['energyHa'], parent.e_tot-1e-4)
        self.assertLess(r['instabilitySearch']['trialEnergyHa'], parent.e_tot)
        self.assertEqual(r['warnings'], ['competing-solutions'])
        self.assertEqual(r['state'], 'review')
        self.assertEqual(len(r['branches']), 3)
        self.assertTrue(all('competing-solutions' not in b['warnings'] for b in r['branches']))
        self.assertEqual(mf.max_memory, 512)
        json.dumps(r, allow_nan=False)

    def test_spin_warning_prevents_replacement(self):
        for mf in (make('N 0 0 0;O 0 1.1 .465;O 0 -1.1 .465', 1),
                   make('N 0 0 0;N 0 0 1.098', 1, 1, '6-31g')):
            original, _, r = a['solve'](mf, mode='search')
            self.assertFalse(r['instabilitySearch']['selected'])
            self.assertFalse(r['internalStable'])
            alternative = r['branches'][-1]
            self.assertTrue(alternative['internalStable'])
            self.assertIn('spin-contamination', alternative['warnings'])
            self.assertIn('unstable', r['warnings'])
            self.assertLess(alternative['energyHa'], original.e_tot)

    def test_limits_and_custom_checks(self):
        mf = make().run()
        fast = a['packed_uhf'](mf)
        with patch.object(mf, 'stability', wraps=mf.stability) as backend:
            self.assertIsNone(a['_small_uhf_mode'](mf, fast))
            _, _, r = a['solve'](mf, mode='verify')
            backend.assert_called_once()
            self.assertNotIn('lowestInternalCurvatureHa', r)
        mf.max_memory = .01
        self.assertIsNone(a['_small_uhf_mode'](mf, fast))
        _, _, r = a['solve'](make(), mode='search', fast_pairs=False)
        self.assertEqual(len(r['branches']), 2)
        self.assertNotIn('lowestInternalCurvatureHa', r)
        _, _, r = a['solve'](make(), initial=mf.make_rdm1(), mode='search')
        self.assertNotIn('instabilitySearch', r)

    def test_no_unverified_switch(self):
        with patch.dict(a['solve'].__globals__, verify_rebuild=lambda *args: False):
            mf, _, r = a['solve'](make(), mode='search')
            self.assertFalse(r['instabilitySearch']['selected'])
            self.assertFalse(r['internalStable'])
            self.assertIn('unstable', r['warnings'])

    def test_parallel(self):
        previous = lib.num_threads()
        mf, _, r = a['solve'](make(), mode='search', cores=2)
        self.assertEqual(previous, lib.num_threads())
        self.assertEqual(r['workers'], 2)
        self.assertTrue(r['instabilitySearch']['selected'])
        self.assertTrue(r['internalStable'])
        self.assertEqual(len(r['branches']), 3)


if __name__ == '__main__':
    unittest.main()
