"""Only anchored molecular clusters should receive the tight HF metric."""
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here/'joined' if (here/'joined/relax.py').is_file() else here.parent/'bridge'))
import relax


@patch.dict(os.environ, AETHER_CLUSTER_METRIC="auto")
class Anchored(unittest.TestCase):
    def setUp(self):
        self.plan = dict(atoms=[['O',0.,0.,0.],['O',2.94,0.,0.],['H',.96,.02,.0],
            ['H',-.26,.93,.01],['H',3.14,-.5,.82],['H',3.17,-.5,-.82]],
            frozen=[0,1],method='HF',engine='pyscf',charge=0,multiplicity=1,
            coordinate=[0,2],optimizer='lbfgs',gradient=1.e-6)

    def test_tangent_positive(self):
        p = self.plan
        edges = relax._bond_graph(p)
        self.assertEqual(edges,[(2,0),(3,0),(4,1),(5,1)])
        self.assertEqual(edges,relax._bond_graph(dict(p,coordinate=[2,0])))
        x = np.array([r[1:] for r in p['atoms']])
        u = relax.normal(x,p)[1]
        probe = np.sin(x+1)
        probe[:2] = 0.
        probe -= u*np.sum(u*probe)
        step = relax._model_action(probe,x,edges,p['frozen'],u)
        self.assertLess(abs(np.sum(step*u)),1.e-12)
        np.testing.assert_array_equal(step[:2],0.)
        self.assertGreater(np.sum(step*probe),0.)
        step = relax._trial_step(probe,dict(trust=.05,rejected=0),[],(x,edges,p['frozen'],u,False))
        self.assertLess(np.sum(step*probe),0.)
        self.assertLessEqual(np.max(np.linalg.norm(step,axis=1)),.05000000001)

    def test_fallback(self):
        p = self.plan
        for options in (dict(gradient=1.e-5),dict(followSurface=True),dict(method="PBE0"),
                dict(charge=1),dict(multiplicity=2),dict(engine="orca"),dict(optimizer="steepest"),
                dict(frozen=[2,5]),dict(frozen=[0,1,3]),dict(coordinate=[0,1]),
                dict(coordinate=[0,2,1]),dict(charges=[[1.,2.,3.,4.]])):
            self.assertIsNone(relax._bond_graph(dict(p,**options)),options)
        with patch.dict(os.environ,AETHER_CLUSTER_METRIC='off'):
            self.assertIsNone(relax._bond_graph(p))
        # A shared proton, an unattached hydrogen and a mobile heavy atom.
        for changed in (['H',1.2,0,0],['H',0.,4.,0.],['O',-.32,1.41,0.]):
            geom = p['atoms'].copy()
            geom[3] = changed
            if changed[1]==1.2:
                geom[1] = ['O',2.35,0,0]
            self.assertIsNone(relax._bond_graph(dict(p,atoms=geom)))

if __name__=='__main__':
    unittest.main()
