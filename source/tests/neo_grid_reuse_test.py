"""Fixed-geometry NEO-DFT AO reuse, with independent uncached SCF controls."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'
os.environ['PYSCF_CONFIG_FILE'] = os.devnull

import numpy as np
from pyscf import dft, gto, lib

lib.num_threads(1)
neo = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/multicomponent.py'))
scope = neo['mean_field'].__globals__


def reference():
    mol = gto.M(atom='Li 0 0 0; H 0 0 1.5957', basis='sto-3g', verbose=0, max_memory=512)
    mf = dft.RKS(mol, xc='pbe0')
    mf.conv_tol = 1.e-11
    mf.chkfile = None
    mf.kernel()
    assert mf.converged
    return mol, mf


class NuclearGridReuse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mol, cls.ref = reference()
        cls.spec = dict(kind='NEO-DFT', method='pbe0', epc='none', neoDftSolver='standard', nuclei=[dict(atom=2, isotope='D')])

    def test_nested_ks_reuses_tiles_without_changing_electronic_or_nuclear_state(self):
        kernel = neo['_neo_grid_kernel']()
        events = []
        def monitor(mf, *, shared, dm0):
            original = mf._numint
            stats = {}
            events.append((shared, bool(shared), stats))
            value = kernel(mf, shared=shared, dm0=dm0, cache_stats=stats)
            self.assertIs(mf._numint, original)
            return value

        old, new = {}, {}
        with patch.dict(scope, _neo_grid_kernel=lambda: monitor):
            with patch.dict(os.environ, AETHER_NEO_GRID_CACHE='0'):
                baseline = neo['calculate'](self.mol, self.ref, self.spec, state=old)
            self.assertEqual(events, [])
            with patch.dict(os.environ, AETHER_NEO_GRID_CACHE='1'):
                result = neo['calculate'](self.mol, self.ref, self.spec, state=new)
        self.assertTrue(result['converged'] and baseline['converged'])
        self.assertGreater(len(events), 1)
        self.assertEqual(len(events), len(result['trace']))
        self.assertFalse(events[0][1])
        self.assertTrue(all(x[1] for x in events[1:]))
        self.assertTrue(all(s is events[0][0] and not s for s, _, _ in events))
        self.assertTrue(all(st['reusedGridPasses'] > 0 and 0 < st['cachedAOBytes'] <= 0.16*512e6
                            for _, _, st in events))
        self.assertEqual(result['trace'], baseline['trace'])
        self.assertEqual(result['energyHa'], baseline['energyHa'])
        np.testing.assert_array_equal(new['de'], old['de'])
        np.testing.assert_array_equal(new['dp'], old['dp'])
        np.testing.assert_array_equal(new['mf'].mo_occ, old['mf'].mo_occ)
        np.testing.assert_array_equal(new['mf'].mo_energy, old['mf'].mo_energy)

    def test_budget_falls_back_without_retaining_tiles(self):
        kernel = neo['_neo_grid_kernel']()
        stats = []
        def limited(mf, *, shared, dm0):
            mf.max_memory = 1
            event = {}
            stats.append(event)
            value = kernel(mf, shared=shared, dm0=dm0, cache_stats=event)
            self.assertFalse(shared)
            return value
        with patch.dict(scope, _neo_grid_kernel=lambda: limited), \
                patch.dict(os.environ, AETHER_NEO_GRID_CACHE='1'):
            result = neo['calculate'](self.mol, self.ref, self.spec)
        self.assertTrue(result['converged'])
        self.assertTrue(stats)
        self.assertTrue(all(s['cachedAOBytes'] == s['reusedGridPasses'] == 0 for s in stats))


if __name__ == '__main__':
    unittest.main()
