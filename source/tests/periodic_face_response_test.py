"""Compare two-k-point stress response to direct dense, cold SCFs."""
from pathlib import Path
import copy
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np

here = Path(__file__).resolve().parent
if (here/'axes_periodic_neo.py').is_file():
    neo = runpy.run_path(str(here/'bench.py'))['load_variant']('axes')[0]
else:
    neo = runpy.run_path(str(here.parent/'bridge/periodic_neo.py'))


class FaceResponse(unittest.TestCase):
    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'), 'Periodic solver')
    def test_clamped_and_quantum_sites(self):
        from pyscf import lib
        a = 2.04
        job = dict(kind='periodicNEO', sites=[2], cores=1, toleranceHa=1.e-10,
                   kineticLattice='overlap', gradient=True, maxCycles=80, fftMesh=[51]*3,
                   exponents=[2,4,8,16,32,64,128], memoryMB=1536, symmetry='time-reversal',
                   bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.), dict(el='H',x=a,y=a,z=a)],
                              mesh=[1,1,2], basis='gth-szv', precision=1.e-4,
                              cell=[[0.,a,a],[a,0.,a],[a,a,0.]]),
                   optimization=dict(isotope='H', atoms=[2], tolerance=1.e-6, stressStep=.001))
        p, b = neo['validate'](job)
        solve = neo['_solve']
        def probe(strain, cache, cold=False):
            moved = copy.deepcopy(b)
            transform = np.eye(3)
            transform[0,0] += strain
            moved['cell'] = (np.array(b['cell']) @ transform).tolist()
            for site in moved['atoms']:
                site['x'] *= 1.+strain
            opt = dict(p,gradient=False, optimization=None, aoMode='reciprocal', bands=moved)
            if cold:
                opt.update(toleranceHa=1.e-11, radialMode='dense')
            return solve(opt, moved, strain_seed=cache)
        seed = dict(stencil=[], secants={}, bloch=[], starts=0, retries=0, extraCycles=0)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_FACE_RESPONSE='auto',
                AETHER_BLOCH_SECANTS='auto', AETHER_STRAIN_HALF='auto'):
            solve(dict(p,optimization=None), b, strain_seed=seed)
            self.assertFalse(seed['secants'])
            saved = copy.deepcopy(seed)
            probe(-.001,seed)
            self.assertEqual(set(seed['secants']), {None,'H','D'})
            paired = probe(.001,seed)
            self.assertGreater(seed.get('predictions',0),0)
            with patch.dict(os.environ, AETHER_FACE_RESPONSE='off'):
                probe(-.001,saved)
                baseline = probe(.001,saved)
                self.assertFalse(saved['secants'])
                self.assertFalse(saved.get('predictions',0))
            dense = probe(.001,None,True)
            for record in (paired, baseline):
                self.assertEqual(record['inequivalentK'],2)
                for k in ('clamped','H','D'):
                    v,ref = record[k], dense[k]
                    self.assertFalse(v['metallic'])
                    self.assertAlmostEqual(v['electrons'],4.,delta=1.e-12)
                    self.assertLessEqual(v['trace'][-1]['residualHa'],1.e-10)
                    self.assertAlmostEqual(v['energyHa'],ref['energyHa'],delta=1.e-10)
                    self.assertAlmostEqual(v['gapEV'],ref['gapEV'],delta=1.e-7)
                    for x,y in zip(v['points'],ref['points'],strict=True):
                        self.assertEqual(x['k'], y['k'])
                        np.testing.assert_allclose(x['energiesEV'],y['energiesEV'],rtol=0,atol=1.e-7)
                    for x,y in zip(v.get('sites',[]),ref.get('sites',[]),strict=True):
                        self.assertAlmostEqual(x['rmsA'],y['rmsA'],delta=1.e-8)
                        np.testing.assert_allclose(x['coefficients'],y['coefficients'],rtol=0,atol=1.e-8)


if __name__ == '__main__':
    unittest.main()
