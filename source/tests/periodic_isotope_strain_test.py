"""H and D trial fields on the same finite strain stencil."""
import copy
import json
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


class StrainTransfer(unittest.TestCase):
    def test_half_step_uses_actual_cell_and_correct_sign(self):
        bracket=neo['_strain_bracket']
        base=np.array([[0,2.,2.],[2.,0.,2.],[2.,2.,0.]])
        history=[]
        for i,j in ((0,0),(1,1),(2,2),(1,2),(0,2),(0,1)):
            m=np.zeros((3,3))
            m[i,j]=m[j,i]=.001
            for sign in (-1,1):
                fields=tuple(np.eye(3)*(level+sign) for level in (1,2,4,8))
                history.append((base@(np.eye(3)+m*sign),fields))
        self.assertIsNone(bracket(history[:-1],base))
        self.assertIsNone(bracket(history,base))
        for i,(cell,fields) in enumerate(history):
            mid=bracket(history,(cell+base)*.5)
            for level,field in zip((1,2,4,8),mid):
                np.testing.assert_array_equal(field,np.eye(3)*(level+(.5 if i%2 else -.5)))
        history[0]=(history[0][0],None)
        self.assertIsNone(bracket(history,(history[1][0]+base)*.5))

    def test_guard_and_accounting(self):
        q=json.loads((root/'examples/periodic-neo.json').read_text())
        q.update(gradient=False,cores=1,aoMode='reciprocal',toleranceHa=1.e-9,
                 fftMesh=[55]*3,memoryMB=1536,exponents=[2,4,8,16,32,64,128])
        q['bands'].update(mesh=[1]*3,precision=1.e-5)
        solve=neo['_solve']
        def point(scale,cache):
            job=copy.deepcopy(q)
            b=job['bands']
            b['cell']=(np.asarray(b['cell'])*scale).tolist()
            for atom in b['atoms']:
                for axis in 'xyz':
                    atom[axis]*=scale
            return solve(*neo['validate'](job),strain_seed=cache)

        cache=dict(starts=0,retries=0,extraCycles=0,stencil=[])
        with lib.with_omp_threads(1):
            point(1.,cache)
            self.assertNotIn('isotopeStarts',cache)
            self.assertFalse(np.shares_memory(cache['shifts']['H'],cache['shifts']['D']))
            standard=copy.deepcopy(cache)
            del standard['stencil']
            retry=copy.deepcopy(cache)
            reference=point(1.0001,standard)
            out=point(1.0001,cache)
            self.assertEqual(cache['isotopeStarts'],dict(H=1,D=1))
            self.assertEqual(cache['discardedCycles'],dict(H=0,D=0))
            self.assertEqual(cache['isotopeRetries'],dict(H=0,D=0))
            original=neo['_strain_guess']
            def biased(*args,**kwargs):
                guess=original(*args,**kwargs)
                return guess+.1*np.eye(guess.shape[-1]) if 'base' in kwargs else guess
            with patch.dict(solve.__globals__,_strain_guess=biased):
                again=point(1.0001,retry)
            self.assertEqual(retry['isotopeRetries'],dict(H=1,D=1))
        for tag in ('H','D'):
            self.assertGreater(retry['discardedCycles'][tag],0)
            self.assertEqual(again[tag],reference[tag])
            a,b=reference[tag],out[tag]
            self.assertLess(len(b['trace']),len(a['trace']))
            self.assertLess(abs(a['energyHa']-b['energyHa']),1.e-10)
            self.assertLess(abs(a['sites'][0]['rmsA']-b['sites'][0]['rmsA']),1.e-9)
            self.assertLess(b['nuclearResidualHa'],1.e-8)
            self.assertLess(b['trace'][-1]['residualHa'],1.e-8)
            self.assertLess(abs(a['electrons']-b['electrons']),1.e-9)


if __name__=='__main__':
    unittest.main()
