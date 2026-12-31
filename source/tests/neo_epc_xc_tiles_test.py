"""Small EPC acceptance and GGA tile controls. Use without a PySCF calculation."""
import os
from pathlib import Path
import runpy
import unittest
from types import SimpleNamespace

import numpy as np

here=Path(__file__).resolve().parent
staged=(here/'before_neo_dft_fast.py').exists()
if staged:
    version=os.getenv("AETHER_EPC_TEST","both")
    assert version in ("trial","both","batch","before")
    path=here/(version+'_neo_dft_fast.py')
else:
    path=here.parent/'bridge/neo_dft_fast.py'
solver=runpy.run_path(str(path))


class BatchedXC(unittest.TestCase):
    def test_exact_tiles_and_partial_end(self):
        rng=np.random.default_rng(386)
        n=4
        size=4*2048+123
        ao_values=rng.normal(size=(4,size,n))
        grid=SimpleNamespace(coords=np.arange(size),weights=rng.random(size))
        class Integration:
            def __init__(self):
                self.sizes=[]
            def eval_ao(self,m,ids,deriv):
                return ao_values[:,ids,:]
            def eval_xc_eff(self,xc,rho,deriv,xctype,spin):
                self.sizes.append(rho.shape[-1])
                return rho[0]**2+rho[3],rho*.75
        cases={q:SimpleNamespace(_numint=Integration(),max_memory=q,mol=SimpleNamespace(nao=n),xc='pbe0') for q in (128,768)}
        jobs={q:solver['_xc_cache'](mf,grid) for q,mf in cases.items()}
        for _ in range(2):
            a=rng.normal(size=(n,n))
            d=a.T@a
            e,x=jobs[128](d)
            v,y=jobs[768](d)
            self.assertEqual(e,v)
            np.testing.assert_array_equal(x,y)
        self.assertEqual(cases[128]._numint.sizes,[2048]*4+[123]+[2048]*4+[123])
        self.assertEqual(cases[768]._numint.sizes,[8192,123]*2)


if __name__=='__main__':
    unittest.main()
