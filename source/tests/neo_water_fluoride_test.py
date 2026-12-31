"""Strict NEO-HF relaxation of a mixed hydrogen bonded dimer."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
neo = calculate.__globals__['_engine']('neo_geometry.py')
points = np.array([[.02,-.04,.03],[.54,.72,.41],[.48,-.83,.39],
                   [-2.64,.03,.05],[-1.66,.08,.11]])
labels = ('O','H','H','F','H')
indices = (0,1,2,3,4)


def request():
    return dict(kind='NEO-HF', atoms=[dict(el=t, **dict(zip('xyz',x.tolist())))
                for t,x in zip(labels,points)], charge=0, basis='sto-3g', cores=1,
                memoryMB=768, nuclei=[dict(atom=5,isotope='D'),dict(atom=2,isotope='H')],
                neoOptimize=True, steps=40, neoGradientTol=3.e-7)


class MixedDimer(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ,AETHER_JOINT_NEO='1',AETHER_NEO_JOINT_GEOMETRY='1',
                         AETHER_NEO_OPT_PATH='auto',AETHER_NEO_WATER_HF='auto',
                         AETHER_OPT_METRIC='auto')
        env.start()
        self.addCleanup(env.stop)

    def test_detection(self):
        def molecule(x, order=indices):
            return gto.M(atom=[(labels[i],x[i]) for i in order],basis='sto-3g',verbose=0)
        q = request()
        find = neo['_water_fluoride']
        mol = molecule(points)
        self.assertEqual(find(mol,q),indices)
        y = points@np.array([[0.,.6,-.8],[1.,0.,0.],[0.,-.8,-.6]])+[.4,.1,-.2]
        self.assertEqual(find(molecule(y,[3,2,4,0,1]),dict(q,nuclei=[dict(atom=3,isotope='H')])),
                         (3,1,4,0,2))
        for change in (dict(kind='NEO-DFT'),dict(basis='cc-pvdz'),dict(neoGradientTol=3.e-5),
                       dict(nuclei=q['nuclei'][1:]),dict(nuclei=q['nuclei']*2),dict(nuclei=None),
                       dict(nuclei=[None]),dict(nuclei=[dict(atom=5,isotope='T')])):
            self.assertIsNone(find(mol,dict(q,**change)))
        for i,pt in ((4,[-2.64,1.,0.]),(4,[-1.25,0.,0.]),(1,[-.94,.06,.04]),(3,[-3.55,0.,0.])):
            x = points.copy()
            x[i] = pt
            self.assertIsNone(find(molecule(x),q))
        for change in ({'AETHER_OPT_METRIC':'identity'},{'AETHER_NEO_WATER_HF':'off'}):
            with patch.dict(os.environ,change):
                self.assertIsNone(find(mol,q))

    def test_derivatives_and_rank(self):
        for linear in (True,False):
            x = points/lib.param.BOHR
            if linear:
                x[4] = x[3]+.36*(x[0]-x[3])
            q,chart = neo['_water_fluoride_chart'](x,indices)
            np.testing.assert_allclose(chart(q)[0],x,atol=1.e-14,rtol=0)
            for p in (q,q+np.array([.11,-.03,.02,.01,-.06,.26,-.17,.15,.22])):
                y,j = chart(p)
                np.testing.assert_allclose(y.mean(0),x.mean(0),rtol=0,atol=2.e-14)
                translation = np.tile(np.eye(3),(5,1))
                rotation = np.column_stack([np.cross(y,a).ravel() for a in np.eye(3)])
                self.assertEqual(np.linalg.matrix_rank(np.column_stack([j,translation,rotation])),15)
                for i,h in enumerate(np.eye(9)*1.e-6):
                    fd = (chart(p+h)[0]-chart(p-h)[0])/(2.e-6)
                    np.testing.assert_allclose(j[:,i],fd.ravel(),rtol=0,atol=2.e-9)

    def test_restart(self):
        x = points/lib.param.BOHR
        v = x[3]-x[0]
        axis = v/np.linalg.norm(v)
        x[3:] += 4.05*axis-v
        optimum = x.copy()
        optimum[0] += .10*axis
        optimum[3] -= .10*axis
        def evaluate(y):
            g = y-optimum
            return dict(energyHa=float((g*g).sum()/2)),g.ravel()
        audit = {}
        neo['_bfgs'](x,evaluate,lambda a:(a[0]['energyHa'],a[1]),1,mixed=(indices,audit))
        self.assertEqual(audit['cartesianRestart'],1)

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
    def test_deuterated_donor(self):
        q = request()
        with lib.with_omp_threads(1):
            z = calculate(q,advanced=True)
            g = z['neoGeometry']
            self.assertEqual(g['clampedPath']['metric'],'water-hf')
            self.assertGreater(g['clampedPath']['projected'],0)
            self.assertEqual(g['evaluations'],len(g['frames'])+g['rejectedEvaluations'])
            self.assertLessEqual(z['maxGradientHaBohr'],q['neoGradientTol'])
            self.assertEqual(z['trace'][-1]['stage'],'full-verification')
            self.assertEqual([p['isotope'] for p in z['nuclei']],['D','H'])
            cold = {k:v for k,v in q.items() if k not in ('steps','neoOptimize','neoGradientTol')}
            other = calculate(dict(cold,atoms=z['atoms'],gradient=True),advanced=True)
            self.assertLess(abs(z['energyHa']-other['energyHa']),1.e-10)
            np.testing.assert_allclose(z['gradientHaBohr'],other['gradientHaBohr'],rtol=0,atol=1.e-8)
            for a,b in zip(z['nuclei'],other['nuclei'],strict=True):
                np.testing.assert_allclose(a['densityAO'],b['densityAO'],rtol=0,atol=1.e-8)


if __name__=='__main__':
    unittest.main()
