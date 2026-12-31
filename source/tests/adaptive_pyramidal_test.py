"""Geometry guards for the optional RHF surface search preconditioner."""
import itertools
from pathlib import Path
import sys
import unittest

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here/'both' if (here/'both/relax.py').is_file() else here.parent/'bridge'))
import relax


def neighbour_vectors(x):
    vectors = x[1:]-x[0]
    return [(i,v/np.linalg.norm(v),np.linalg.norm(v)) for i,v in enumerate(vectors,1)]


class PyramidalTest(unittest.TestCase):
    def setUp(self):
        self.x=np.array([[0.,0.,0.],[1.2,0.,0.],[-.5,.9,0.],[-.53,-.9,0.]])
        self.plan=dict(coordinate=[0,1],trust=.06)
        self.edges=[(1,0),(2,0),(3,0)]

    def test_volume_gradient_and_permutations(self):
        x=self.x.copy()
        x[3,2]=.05
        v=neighbour_vectors(x)
        g=relax._pyramidal_direction(x,0,v)
        def volume(y):
            return np.linalg.det(np.stack([r[1] for r in neighbour_vectors(y)]))
        # Pure geometry differentiation, no Hamiltonian or SCF call.
        h=1.e-6
        fd=np.array([(volume(x+h*e)-volume(x-h*e))/(2*h)
                     for e in np.eye(x.size).reshape((-1,)+x.shape)]).reshape(x.shape)
        np.testing.assert_allclose(g,fd/np.linalg.norm(fd),atol=1.e-10,rtol=0.)
        for seq in itertools.permutations(v):
            alt=relax._pyramidal_direction(x,0,seq)
            np.testing.assert_allclose(np.outer(g,g),np.outer(alt,alt),atol=1.e-14,rtol=0.)
        np.testing.assert_allclose(g.sum(axis=0),0.,atol=1.e-14)
        np.testing.assert_allclose(np.cross(x,g).sum(axis=0),0.,atol=1.e-14)

    def test_skip_nonplanar_and_degenerate(self):
        x=self.x.copy()
        self.assertIsNone(relax._pyramidal_direction(x,0,neighbour_vectors(x)[:2]))
        x[3,2]=.8
        self.assertIsNone(relax._pyramidal_direction(x,0,neighbour_vectors(x)))
        x[:,1:]=0.
        self.assertIsNone(relax._pyramidal_direction(x,0,neighbour_vectors(x)))

    def test_metric_preserves_tangent_and_trust(self):
        x=self.x
        u=relax.normal(x,self.plan)[1]
        g=relax._pyramidal_direction(x,0,neighbour_vectors(x))
        default=relax._model_action(g,x,self.edges,[],u)
        corrected=relax._model_action(g,x,self.edges,[],u,True)
        self.assertGreater(np.vdot(corrected,g),0.)
        self.assertLess(np.linalg.norm(corrected),np.linalg.norm(default))
        self.assertAlmostEqual(np.vdot(corrected,u),0.,places=12)
        lane=dict(trust=.01,rejected=0)
        dx=relax._trial_step(g,lane,[],(x,self.edges,[],u,True))
        self.assertLess(np.vdot(dx,g),0.)
        self.assertLessEqual(np.linalg.norm(dx,axis=1).max(),lane['trust']+1.e-14)


if __name__=='__main__':
    unittest.main()
