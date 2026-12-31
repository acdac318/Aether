"""Geometry-local electronic force reuse must preserve the original SCF state."""
from pathlib import Path
import importlib.util
import json
import runpy
import time
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
P = runpy.run_path(str(ROOT/'bridge/atom_pimd.py'))


@unittest.skipUnless(importlib.util.find_spec('pyscf'), 'Optional PySCF is not installed')
class BeadForces(unittest.TestCase):
    def forces(self, method):
        job = json.loads((ROOT/'examples/pimd-water.json').read_bytes())
        job['potential']['method'] = method
        if method == 'RHF':
            job['potential'].pop('gridLevel')
            job['potential']['reuseDensity'] = False
        j, xyz, _, names, _ = P['inputs'](job)
        return P['ElectronicForces'](j, names, xyz, time.perf_counter()+100)

    def test_audit_is_independent_and_cache_is_per_geometry(self):
        from pyscf import lib
        with lib.with_omp_threads(1):
            f = self.forces('PBE')
            kernel, seed = f.grid_kernel, f.seed
            stats, guesses = [], []
            def traced(mf, **kw):
                cached = {}
                stats.append(cached)
                original = mf._numint
                energy = kernel(mf, cache_stats=cached, **kw)
                self.assertIs(mf._numint, original)
                return energy
            def guess(mf):
                guesses.append(mf)
                return seed(mf)
            f.grid_kernel, f.seed = traced, guess
            _, _, _, dm, _, _ = f._frame((0, f.mol, None, False))
            xyz = f.mol.atom_coords(unit='Angstrom')
            xyz[1,0] += .001
            other = f.mol.set_geom_(xyz, unit='Angstrom', inplace=False)
            _, _, _, _, counts, errors = f._frame((0, other, dm, True))
            self.assertEqual(counts['scfCalls'], 2)
            self.assertLess(errors[1], 1e-4)
            self.assertEqual(len(guesses), 1)
            self.assertEqual(len(stats), 2)
            self.assertTrue(all(s['reusedGridPasses'] > 0 for s in stats))

    def test_energy_force_density_and_cycles(self):
        from pyscf import lib
        for method in ('RHF', 'PBE', 'B3LYP', 'PBE0'):
            with self.subTest(method=method), lib.with_omp_threads(1):
                f = self.forces(method)
                a, b = [dict(scfCalls=0, scfCycles=0, coldRetries=0) for _ in range(2)]
                before = f.solve(f.mol, None, a, plain=True)
                after = f.solve(f.mol, None, b)
                self.assertEqual(a,b)
                for x, y in zip(before, after):
                    np.testing.assert_allclose(x,y,rtol=0,atol=1e-11)


if __name__ == '__main__':
    unittest.main()
