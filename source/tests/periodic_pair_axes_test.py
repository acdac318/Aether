"""Two active H coordinates on separate molecules in a fixed cell."""
from pathlib import Path
import copy
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

fixtures=runpy.run_path(str(Path(__file__).with_name('periodic_pair_axis_test.py')))
grad,neo,checks=(fixtures[k] for k in ('grad','neo','checks'))
bohr=neo['BOHR_A']


def sample():
    q=fixtures['cell']()
    q['optimization'].update(atoms=[2,4],maxSteps=40)
    return q


def coords(b):
    return np.array([[a[k] for k in 'xyz'] for a in b['atoms']])/bohr


class TwoAxes(unittest.TestCase):
    def test_metric(self):
        q=sample()
        xyz=coords(q['bands'])
        lat=np.array(q['bands']['cell'])/bohr
        f=np.array([[.004,.003,.022],[-.005,-.003,-.062]])
        def metric(x,ids,g):
            axes=[grad['_hydrogen_axis'](x,lat,i) for i in ids]
            return grad['_independent_pair_metric'](axes,g.ravel())
        m,info=metric(xyz,[1,3],f)
        self.assertTrue((np.linalg.eigvalsh(m)>0).all())
        self.assertTrue(np.array_equal(m,m.T))
        self.assertFalse(m[:3,3:].any())
        self.assertEqual(info['initialBondPartners'],[1,3])
        self.assertLessEqual(np.linalg.norm(m@f.ravel()),.25+1.e-14)
        xyz[3]+=lat[0]
        v,rev=metric(xyz,[3,1],f[::-1])
        self.assertEqual(rev['initialBondPartners'],[3,1])
        order=[3,4,5,0,1,2]
        np.testing.assert_allclose(v,m[np.ix_(order,order)],rtol=0,atol=1e-12)
        for bad in (np.zeros(3),np.ones(3),np.full(3,np.nan)):
            self.assertIsNone(metric(xyz,[1,3],np.stack([bad,f[1]])))

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','SciPy hess_inv0')
    def test_line_search_and_guards(self):
        def simulate(ids,*,gap=4.,switch='auto',metric=None):
            q=sample()
            q['optimization'].update(atoms=ids)
            if metric:q['optimization'].update(initialMetric=metric)
            p,b=neo['validate'](q)
            ref=coords(b)
            first=ref[1::2]-ref[::2]
            target=first+np.array([[.001,.003,-.05],[.002,-.001,.038]])
            count=[]
            def solve(job,bs,start):
                x=coords(bs)
                count.append(x)
                delta=x[1::2]-x[::2]-target
                g=delta*np.array([.24,.11,.82])
                force=np.empty_like(x)
                force[::2],force[1::2]=-g,g
                st=dict(trace=[{}],energyHa=float(.5*np.sum(delta*g)),gradientType='analytic',
                        gradientHaBohr=force.tolist(),translationResidualHaBohr=0.,gapEV=gap,metallic=False)
                return dict(converged=True,clamped=st,H=st,D=st,aoEvaluation='reciprocal',
                            mesh=bs['mesh'],fftMesh=p['fftMesh'],warnings=[])
            with patch.dict(os.environ,AETHER_BOND_METRIC=switch):
                g=grad['optimize'](p,b,solve,bohr)['geometry']
            self.assertTrue(g['converged'])
            self.assertEqual(g['geometrySolves'],len(count))
            self.assertEqual(g['steps']+1+g['rejectedTrials'],len(count))
            self.assertEqual(g['scfCycles'],dict.fromkeys(('clamped','H','D'),len(count)))
            self.assertFalse(np.array_equal(count[0],count[1]))
            for i in set(range(4)).difference(j-1 for j in ids):
                np.testing.assert_array_equal(count[0][i],count[-1][i])
            return g
        for ids in ([2,4],[4,2]):
            g=simulate(ids)
            self.assertEqual(g['initialMetric'],'pair-axes')
            self.assertGreater(g['rejectedTrials'],0)
        for g in (simulate([2,1]),simulate([2,4],metric='identity'),
                  simulate([2,4],gap=1.),simulate([2,4],switch='off')):
            self.assertEqual(g['initialMetric'],'identity')

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT') and
                         np.lib.NumpyVersion(scipy.__version__)>='1.12.0','Periodic NEO gradients')
    def test_two_site_cell_and_replay(self):
        q=sample()
        q['optimization']['atoms'].reverse()
        q['bands']['atoms'][3]['x']+=q['bands']['cell'][0][0]
        with patch.dict(os.environ,AETHER_BOND_METRIC='auto'):
            r=neo['calculate'](q)
        g=r['geometry']
        self.assertEqual(g['initialBondPartners'],[3,1])
        self.assertFalse(checks['rejection'](q,r))
        for change in (dict(initialBondPartners=[1,3]),dict(initialBondPartners=[1,1]),
                       dict(initialTransverseScales=g['initialTransverseScales'][::-1]),
                       dict(rejectedTrials=g['rejectedTrials']+1),dict(isotope='H'),
                       dict(initialInverseScale=0),dict(movableAtoms=[2,4])):
            self.assertTrue(checks['rejection'](q,dict(r,geometry=dict(g,**change))))
        for i in (1,3):
            bad=copy.deepcopy(r)
            bad['D']['gradientHaBohr'][i][0]=1.e-3
            self.assertTrue(checks['rejection'](q,bad))


if __name__=='__main__':
    unittest.main()
