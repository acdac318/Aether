"""Rigid translations are proposals, only for separable bond graphs."""
from pathlib import Path
import sys
import unittest
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here/'both' if (here/'both/relax.py').is_file() else here.parent/'bridge'))
import relax


class SlideTest(unittest.TestCase):
    def test_internal_distances_and_guards(self):
        x=np.array([[0.,0.,0.],[1.3,.2,.1],[-.6,.9,.1],[1.7,.8,-.1]])
        copy=x.copy()
        p=dict(coordinate=[0,1],trust=.05)
        edges=[(1,0),(2,0),(3,1)]
        for d in (-.02,.02):
            target=np.linalg.norm(x[0]-x[1])+d
            y=relax._slide_bridge(x,p,target,edges)
            np.testing.assert_array_equal(x,copy)
            np.testing.assert_allclose(y.mean(0),x.mean(0),atol=1.e-15,rtol=0.)
            self.assertAlmostEqual(np.linalg.norm(y[0]-y[1]),target)
            for i,j in edges[1:]:
                np.testing.assert_allclose(y[i]-y[j],x[i]-x[j],atol=1.e-15,rtol=0.)
            self.assertIsNone(relax._slide_bridge(x,p,target,edges+[(2,3)]))
            for opt in (dict(frozen=[2]),dict(charges=[[1.,0.,0.,9.]]),dict(trust=.001)):
                self.assertIsNone(relax._slide_bridge(x,dict(p,**opt),target,edges))
        x[3]=x[2]+.11*(x[1]-x[0])/np.linalg.norm(x[1]-x[0])
        self.assertIsNone(relax._slide_bridge(x,p,np.linalg.norm(x[0]-x[1])-.03,edges))


if __name__=='__main__':
    unittest.main()
