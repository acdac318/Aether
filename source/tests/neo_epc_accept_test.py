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


class TangentGrid(unittest.TestCase):
    def test_accepted_orbital_is_next_grid(self):
        phi=np.array([[1.,0.],[.3,.8],[0.,.6],[1.,-.8],[.5,.6]])
        w=np.array([.2,.1,.35,.15,.2])
        h=np.diag([.3,1.2])
        for bad in (False,True):
            for rate in (.024,.041):
                rho=np.array([.7,.2,.8,.24,.25])
                visits=[]
                def evaluate(x,curvature=False,functional=None):
                    slope=np.full_like(x,-rate)
                    if curvature:
                        return slope,slope
                    visits.append(x.copy())
                    if bad and len(visits)==2:
                        # This trial must be discarded (both value and derivative).
                        return np.full_like(x,1.e4),np.full_like(x,1.e5)
                    return -rate*x,slope
                start=np.array([.8,.6])
                out=solver['_minimize'](h,start,phi,w,rho,None,evaluate)
                self.assertIsNotNone(out)
                y,amp,energy,weighted,count=out
                self.assertGreater(count,0)
                self.assertEqual(len(visits),1+count+int(bad))
                np.testing.assert_array_equal(amp,phi@y)
                np.testing.assert_array_equal(visits[-1],rho*amp**2)
                np.testing.assert_array_equal(weighted,-rate*w)
                self.assertEqual(energy,float(w@(-rate*visits[-1])))
                linear=h-rate*phi.T@((w*rho)[:,None]*phi)
                self.assertAlmostEqual(float(y@linear@y),np.linalg.eigvalsh(linear)[0],places=13)



if __name__=='__main__':
    unittest.main()
