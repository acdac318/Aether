"""Ritz step length on a projected positive quadratic and unsafe fits."""
import sys
import unittest
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'new' if (here/'new/relax.py').is_file() else here.parent/'bridge'))
import relax

class ProjectedLength(unittest.TestCase):
    def scale(self,g,s,y,a,b):
        arr=lambda x: np.array(x,float).reshape(-1,3)
        g,s,y,a,b=map(arr,(g,s,y,a,b))
        n=np.zeros_like(g)
        n[0,0]=1.
        history=dict(tangent=(g-y).tolist(),lastSecant=(a.tolist(),b.tolist()))
        data={}
        value=relax._plane_length(s,0*s,g,history,n,3,data)
        if value is not None:
            step,delta=map(arr,data['lastSecant'])
            self.assertEqual(step[0,0],0.)
            self.assertEqual(delta[0,0],0.)
        return value,relax._spectral_scale(s,0*s,g,history,n,3)

    def test_two_well_resolved_directions(self):
        for g,expected in [([0,1,0],2.),([0,0,1],.5)]:
            actual,base=self.scale(g,[99,1,1],[7,.5,2],[1,1,-1],[33,.5,-2])
            self.assertAlmostEqual(actual,expected)
            self.assertNotAlmostEqual(actual,base)

    def test_dependencies_or_bad_fit_keep_scalar(self):
        for a,b in [([0,1,0],[0,1,0]),([0,0,1],[0,1,1]),([0,0,1],[0,0,-1])]:
            trial,base=self.scale([0,0,1],[0,1,0],[0,1,0],a,b)
            self.assertEqual(trial,base)
        self.assertEqual(self.scale([0,1,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,1]),(None,None))

    def test_invalid_history(self):
        for vec in ([0,0,0]*2,[0,0,float('nan')]):
            with self.assertRaises(ValueError):
                self.scale([0,0,1],[0,1,0],[0,1,0],vec,[0,0,1])

    def test_unmodelled_gradient_keeps_scalar(self):
        z=[0,0,0]
        a=[0,0,1]+z
        s=[0,1,0]+z
        trial,base=self.scale(z+[0,1,0],s,s,a,[0,0,3]+z)
        self.assertEqual(trial,base)

if __name__=='__main__':
    unittest.main()
