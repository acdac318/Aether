"""Exact shell reuse on a fully movable distorted lattice."""
from pathlib import Path
import copy
import json
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


def tilted():
    q=json.loads((root/'examples/periodic-rocksalt.json').read_text('utf8'))
    q.update(gradient=True,symmetry='time-reversal',cores=1,memoryMB=1536,
             toleranceHa=1.e-9,maxCycles=80,exponents=[2,4,8,16,32,64,128],
             fftMesh=[55,55,55])
    b=q['bands']
    strain=np.array([[.993,.009,.004],[.009,1.003,-.01],[.004,-.01,1.005]])
    b.update(mesh=[1,1,1],precision=1.e-5,cell=(np.asarray(b['cell'])@strain).tolist())
    b['atoms'][1].update(zip('xyz',(2.095*strain[0]).tolist()))
    return q


class ForceReuse(unittest.TestCase):
    @patch.dict(os.environ,AETHER_NEO_GRADIENT='1',AETHER_FIXED_MESH='auto')
    def test_moving_sites_rebuild_phases_and_reuse_only_lattice_data(self):
        try:
            import pyscf
        except ImportError:
            self.skipTest('PySCF unavailable')
        if pyscf.__version__!='2.15.1':
            self.skipTest('fixed-mesh route restricted to PySCF 2.15.1')
        q=tilted()
        q['optimization']=dict(isotope='H',atoms=[1,2],maxSteps=9,tolerance=1e-6,
                               initialMetric='inversion',trialIsotopeOnly=False)
        gm=neo['_gamma_module']('periodic_gradient.py')
        radial_force=gm['radial_force']
        fields=[]
        def record(*args,**kw):
            fields.append(kw['radial'])
            return radial_force(*args,**kw)
        with patch.dict(gm,radial_force=record):
            fast=neo['calculate'](copy.deepcopy(q))
        self.assertTrue(fast['geometry']['converged'])
        self.assertGreater(len(fields),2)
        self.assertIsNotNone(fields[0].table)
        self.assertTrue(all(f.table is fields[0].table for f in fields))
        self.assertIsNot(fields[0].si,fields[-1].si)
        self.assertFalse(fast['acceleration']['cachedAOBytes'])
        def direct(*args,**kw):
            kw.update(shells=None,radial=None)
            return radial_force(*args,**kw)
        with patch.dict(os.environ,AETHER_FIXED_MESH='off'),patch.dict(gm,radial_force=direct):
            ref=neo['calculate'](copy.deepcopy(q))
        for key in ('geometry','clamped','H','D'):
            self.assertEqual(fast[key],ref[key])


if __name__=='__main__':
    unittest.main()
