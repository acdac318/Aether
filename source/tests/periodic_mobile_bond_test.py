"""Relative secant for the two free sites of a periodic quantum H pair."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

root=Path(__file__).resolve().parents[1]
grad=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


def job():
    return dict(kind='periodicNEO',cores=1,gradient=True,sites=[2,1],toleranceHa=1.e-10,
        bands=dict(atoms=[dict(el='H',x=.21,y=.28,z=.22),dict(el='H',x=1.13,y=.29,z=.236)],
                   mesh=[1]*3,cell=[[2.60,-.10,.18],[.04,2.71,-.07],[.02,.16,2.68]],
                   basis='gth-szv',precision=1.e-4),
        fftMesh=[43]*3,memoryMB=1536,maxCycles=80,
        optimization=dict(isotope='H',atoms=[2,1],maxSteps=10,tolerance=1.e-6,initialMetric='inversion'))


class MobilePair(unittest.TestCase):
    def test_relative_scale_and_order(self):
        lat=np.array([[4.9,.1,0],[.2,5.,0],[.2,-.3,5.1]])
        dx=np.array([-.09,.20,-.78])
        pos=np.array([[0.,0.,0.],.5*lat[2]+dx])
        y=np.array([.001,-.003,-.07])
        scale,h=grad['_bond_metric'](pos,lat,[1],y)
        def lift(g,ix=(0,1)):
            return grad['_inversion_metric'](pos,lat,ix,g,bond=True)
        for order,sign in [([0,1],1.),([1,0],-1.)]:
            g=sign*np.r_[-y,y]
            a,b=lift(g,order)
            self.assertAlmostEqual(a,.5*scale)
            np.testing.assert_array_equal(b,b.T)
            self.assertGreater(np.linalg.eigvalsh(b).min(),0.)
            np.testing.assert_allclose(b@g,sign*.5*np.r_[-dx,dx],atol=1.e-14)
            for u in np.eye(3):
                np.testing.assert_allclose(b@np.r_[u,u],np.r_[u,u],atol=1.e-14)
                np.testing.assert_allclose(b@np.r_[u,-u],.5*np.r_[h@u,-h@u],atol=1.e-14)
        for v in [np.r_[y,y],np.r_[-y,y]+.002,np.r_[y,-y],np.zeros(6),np.full(6,np.nan)]:
            self.assertEqual(lift(v),(None,None))

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','Requires BFGS inverse metric')
    def test_shifted_quadratic_and_opt_out(self):
        # The initial secant points at the half translation. The actual
        # stationary point is displaced and must be found by force calls.
        p,b=neo['validate'](job())
        bohr=neo['BOHR_A']
        target=np.array(b['cell'][0])/(2*bohr)+[.014,-.007,.004]
        calls=[]
        def solve(q,cell,start):
            x=np.array([[a[c] for c in 'xyz'] for a in cell['atoms']])/bohr
            calls.append(x)
            delta=x[1]-x[0]-target
            g=.05*delta
            row=dict(energyHa=.025*(delta@delta),gradientHaBohr=[-g,g],trace=[{}])
            return dict(converged=True,clamped=row,H=row,D=row,warnings=[])
        for flag in ('auto','off'):
            calls.clear()
            with patch.dict(os.environ,AETHER_BOND_METRIC=flag):
                info=grad['optimize'](p,b,solve,bohr)['geometry']
            self.assertTrue(info['converged'])
            self.assertEqual(info['geometrySolves'],len(calls))
            np.testing.assert_allclose(calls[-1][1]-calls[-1][0],target,atol=2.e-5,rtol=0.)
            if flag=='off':
                self.assertEqual(info['initialMetric'],'identity')
            else:
                self.assertEqual(info['initialScaleSubspace'],'relative-bond-secant')
                self.assertGreater(info['geometrySolves'],2)
                np.testing.assert_allclose(calls[1][1]-calls[1][0],np.array(b['cell'][0])/(2*bohr),atol=1.e-13)
    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','Requires BFGS inverse metric')
    def test_gamma_cell_replays_paired_forces(self):
        q=job()
        with patch.dict(os.environ,AETHER_BOND_METRIC='auto'):
            r=neo['calculate'](q)
        g=r['geometry']
        self.assertTrue(r['converged'] and g['converged'])
        self.assertEqual(g['initialScaleSubspace'],'relative-bond-secant')
        self.assertLessEqual(g['evaluations'][-1]['maxGradientHaBohr'],1.e-6)
        q['bands']['atoms']=g['evaluations'][-1]['atoms']
        q.update(optimization=None,radialMode='dense',gammaKernel='reference',toleranceHa=1.e-11)
        cold=neo['calculate'](q)
        for label in ('clamped','H','D'):
            self.assertFalse(r[label]['metallic'])
            self.assertAlmostEqual(r[label]['electrons'],2.,places=9)
            self.assertLess(abs(r[label]['energyHa']-cold[label]['energyHa']),1.e-10)
            np.testing.assert_allclose(r[label]['gradientHaBohr'],cold[label]['gradientHaBohr'],rtol=0,atol=1.e-9)


if __name__=='__main__':
    unittest.main()
