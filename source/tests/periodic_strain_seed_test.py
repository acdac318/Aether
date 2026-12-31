"""Check AO transport, cold fallbacks and the unchanged H/D convergence criteria."""
import copy
import json
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


class StrainSeedTests(unittest.TestCase):
    def test_basis_rotation_and_safety_limits(self):
        core=np.diag([-1.,.3,.6])[None]
        field=np.diag([.04,-.02,.02])[None]
        x=np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,-1.]])
        h=x.T@core@x
        guess=neo['_strain_guess']
        np.testing.assert_allclose(guess((core,field),x,h,1),x.T@(core+field)@x)
        self.assertIsNone(guess((core,field),x,h+.1,1))
        self.assertIsNone(guess((core,-core),x,h,1))

    def test_rebuild_strained_lih(self):
        q=json.loads((root/'examples/periodic-neo.json').read_text())
        q.update(gradient=False,cores=1,aoMode='reciprocal',toleranceHa=1.e-9,
                 fftMesh=[55]*3,memoryMB=1536,exponents=[2,4,8,16,32,64,128])
        q['bands'].update(mesh=[1]*3,precision=1.e-5)
        solve=neo['_solve']
        cache=dict(starts=0,retries=0,extraCycles=0)
        def strained(scale):
            p,b=neo['validate'](copy.deepcopy(q))
            b['cell']=(np.asarray(b['cell'])*scale).tolist()
            b['atoms']=[dict(el=a['el'],**{k:a[k]*scale for k in 'xyz'}) for a in b['atoms']]
            p['bands'].update(cell=b['cell'],atoms=b['atoms'])
            return p,b
        from pyscf import lib
        with lib.with_omp_threads(1):
            solve(*strained(1.),strain_seed=cache)
            self.assertEqual(cache['starts'],0)
            cold=solve(*strained(1.0001))
            warm=solve(*strained(1.0001),strain_seed=cache)
            self.assertEqual((cache['starts'],cache['retries'],cache['extraCycles']),(1,0,0))
            self.assertLess(len(warm['clamped']['trace']),len(cold['clamped']['trace']))
            # Add an unphysical scalar offset to force rejection of an
            # otherwise well-conditioned trial. Recompute from this cell's core.
            helper=neo['_strain_guess']
            def shifted(*args):
                trial=helper(*args)
                return trial+.4*np.eye(trial.shape[-1])
            with patch.dict(solve.__globals__,_strain_guess=shifted):
                retry=solve(*strained(1.0001),strain_seed=cache)
            self.assertEqual((cache['starts'],cache['retries']),(2,1))
            self.assertGreater(cache['extraCycles'],0)
        for key in ('H','D','clamped'):
            self.assertEqual(cold[key],retry[key])
            a,b=cold[key],warm[key]
            self.assertLess(abs(a['energyHa']-b['energyHa']),1.e-10)
            self.assertLess(abs(a['electrons']-b['electrons']),1.e-9)
            self.assertLess(b['trace'][-1]['residualHa'],1.e-8)
            np.testing.assert_allclose(a['points'][0]['energiesEV'],b['points'][0]['energiesEV'],
                                       atol=1.e-7,rtol=0.)


if __name__=='__main__':
    unittest.main()
