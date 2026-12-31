"""Constrained preconditioning must leave the physics and user settings alone."""
import unittest
from pathlib import Path
import sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'new' if (here/'new/relax.py').exists() else here.parent/'bridge'))
import relax

class BondMetric(unittest.TestCase):
    def setUp(self):
        self.p=dict(atoms=[['O',0.,0.,0.],['O',1.43,0.,0.],['H',-.17,.97,0.],
                          ['H',1.6,.27,.91]],method='HF',engine='pyscf',coordinate=[0,1],
                    charge=0,multiplicity=1,frozen=[0])
        self.x=np.asarray([a[1:] for a in self.p['atoms']])
        self.u=relax.normal(self.x,self.p)[1]
        self.edges=relax._bond_graph(self.p)

    def test_opt_out_and_guards(self):
        self.assertEqual(self.edges,[(1,0),(2,0),(3,1)])
        self.assertEqual(relax._bond_graph(dict(self.p,optimizer='lbfgs')),self.edges)
        for change in (dict(optimizer='steepest'),dict(frozen=[0,3]),dict(charge=1),
                       dict(charges=[[1.,0.,0.,9.]]),dict(coordinate=[1,0,2]),
                       dict(method='PBE'),dict(engine='orca'),dict(coordinate=[0,3]),
                       dict(atoms=self.p['atoms'][:-1]+[['H',1.,4.,0.]]),
                       dict(atoms=self.p['atoms'][:-1]+[['H',.001,0.,0.]])):
            self.assertIsNone(relax._bond_graph(dict(self.p,**change)))

    def test_tangent_and_rejection(self):
        rng=np.random.default_rng(22)
        frozen=self.p['frozen']
        geometry=(self.x,self.edges,frozen,self.u)
        for j in range(6):
            g=rng.normal(size=self.x.shape)
            g[0]=0.
            g-=np.sum(self.u*g)*self.u
            lane=dict(rejected=0,trust=.065)
            dx=relax._trial_step(g,lane,[],geometry)
            self.assertLess(float(np.sum(g*dx)),0.)
            np.testing.assert_array_equal(dx[0],0.)
            self.assertAlmostEqual(float(np.sum(self.u*dx)),0.)
            half=relax._trial_step(g,dict(rejected=1,trust=.0325),[],geometry)
            np.testing.assert_array_equal(half,.5*dx)
            z=relax._bend_step(self.x,dx,g,lane,self.edges,frozen,self.u)
            self.assertLess(float(np.sum(g*z)),0.)
            np.testing.assert_array_equal(z[0],0.)
            self.assertLessEqual(max(np.linalg.norm(z,axis=1)),.06500000000001)
            q=relax.project(self.x+z,self.p,1.43)
            np.testing.assert_array_equal(q[0],self.x[0])
            self.assertAlmostEqual(np.linalg.norm(q[1]-q[0]),1.43,places=8)

    def test_torsion_retraction(self):
        dx=np.zeros_like(self.x)
        dx[2,2]=.05
        z=relax._bend_step(self.x,dx,-dx,dict(trust=.065),self.edges,[0],self.u)
        self.assertGreater(np.linalg.norm(self.x[2]+dx[2])-np.linalg.norm(self.x[2]),.001)
        self.assertLess(abs(np.linalg.norm(self.x[2]+z[2])-np.linalg.norm(self.x[2])),1.e-9)
        np.testing.assert_array_equal(z[0],0.)

if __name__=='__main__':unittest.main()
