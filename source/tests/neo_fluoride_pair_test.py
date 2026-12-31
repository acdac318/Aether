"""NEO-HF relaxation on two hydrogen fluoride units, including mixed isotopes."""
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
points = np.array([[0.,0.,0.],[.95,.08,.025],[3.14,-.86,.1],[2.72,0.,0.]])
labels = ('F','H','H','F')
pair = (0,1,3,2)


def request():
    return dict(kind='NEO-HF', atoms=[dict(el=t, **dict(zip('xyz',x.tolist())))
                for t,x in zip(labels,points)], charge=0, basis='sto-3g', cores=1,
                memoryMB=768, nuclei=[dict(atom=2,isotope='D'),dict(atom=3,isotope='H')],
                neoOptimize=True, steps=40, neoGradientTol=3.e-7)


class HydrogenFluoridePair(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ,AETHER_JOINT_NEO='1',AETHER_NEO_JOINT_GEOMETRY='1',
                         AETHER_NEO_OPT_PATH='auto',AETHER_NEO_FLUORIDE_PAIR='auto',
                         AETHER_OPT_METRIC='auto')
        env.start()
        self.addCleanup(env.stop)

    def test_selection_and_reordering(self):
        q = request()
        def molecule(x, order=range(4)):
            return gto.M(atom=[(labels[i],x[i]) for i in order],basis='sto-3g',verbose=0)

        find = neo['_fluoride_pair']
        m = molecule(points)
        self.assertEqual(find(m,q), pair)
        rotated = points @ np.array([[.6,0.,.8],[.8,0.,-.6],[0.,1.,0.]]) + [.3,-.4,1.6]
        self.assertEqual(find(molecule(rotated,[2,0,3,1]),
                              dict(q,nuclei=[dict(atom=4,isotope='D')])),(1,3,2,0))
        for spec in (dict(kind='NEO-DFT'), dict(neoGradientTol=3.e-5), dict(basis='cc-pvdz'),
                     dict(nuclei=q['nuclei'][1:]),dict(nuclei=q['nuclei'][:1]*2),
                     dict(nuclei=[None]),dict(nuclei=None)):
            self.assertIsNone(find(m,dict(q,**spec)))
        for end in ([3.65,0.,0.],[1.8,.1,0.],[2.7,-1.4,0.]):
            x = points.copy()
            x[2] = end
            self.assertIsNone(find(molecule(x),q))
        for env in ({'AETHER_OPT_METRIC':'identity'},{'AETHER_NEO_FLUORIDE_PAIR':'off'}):
            with patch.dict(os.environ,env):
                self.assertIsNone(find(m,q))

    def test_linear_donor_is_regular(self):
        x = points/lib.param.BOHR
        for linear in (False,True):
            if linear:
                x[1,1:] = 0.
            q,chart = neo['_fluoride_chart'](x,pair)
            np.testing.assert_allclose(chart(q)[0],x,atol=2.e-14,rtol=0)
            for shift in (np.zeros(6),[.03,.08,-.07,.15,-.13,-.08]):
                y,j = chart(q+shift)
                self.assertEqual(np.linalg.matrix_rank(j),6)
                np.testing.assert_allclose(y.mean(0),x.mean(0),rtol=0,atol=2.e-14)
                for i,dq in enumerate(np.eye(6)*1.e-6):
                    fd = (chart(q+shift+dq)[0]-chart(q+shift-dq)[0])/(2.e-6)
                    np.testing.assert_allclose(j[:,i],fd.ravel(),atol=2.e-9,rtol=0)

    def test_leave_chart_without_losing_step(self):
        x = points/lib.param.BOHR
        x[[2,3],0] -= x[3,0]-4.05
        optimum = x.copy()
        optimum[0,0] += .1
        optimum[3,0] -= .1
        def evaluate(y):
            g = y-optimum
            return dict(energyHa=float((g*g).sum()/2)),g.ravel()
        audit = {}
        neo['_bfgs'](x,evaluate,lambda a:(a[0]['energyHa'],a[1]),1,fluoride=(pair,audit))
        self.assertEqual(audit['cartesianRestart'],1)

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
    def test_mixed_isotopes_and_fresh_force(self):
        q = request()
        with lib.with_omp_threads(1):
            z = calculate(q,advanced=True)
            g = z['neoGeometry']
            self.assertEqual(g['clampedPath']['metric'],'hf-dimer')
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
