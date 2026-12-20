"""Fast checks for the periodic radial treatment and Desktop gateway."""
import copy
import json
import runpy
import unittest
from pathlib import Path
import numpy as np
from scipy.special import erfc

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
gateway=runpy.run_path(str(root/'bridge/materials_study.py'))
source=json.loads((root/'examples/periodic-neo.json').read_text(encoding='utf-8'))

class TestPeriodic(unittest.TestCase):
    def test_domains(self):
        for bad in [dict(sites=[]),dict(sites=[1]),dict(sites=[2,2]),dict(exponents=[1,1]),dict(bands={**source['bands'],'mesh':[7,7,0]}),
                    dict(toleranceHa=0),dict(cores=True),dict(bands={**source['bands'],'xc':'pbe'}),dict(extra='x')]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                neo['validate']({**source,**bad})
        self.assertEqual(neo['validate'](source)[1]['mesh'],[2,2,2])
    def test_bare_hydrogen_scope(self):
        self.assertFalse(neo['validate'](source)[0]['bareHydrogen'])
        control={**source,'bareHydrogen':True}
        self.assertTrue(neo['validate'](control)[0]['bareHydrogen'])
        for bad in [dict(bareHydrogen=1),dict(gradient=True),dict(aoMode='separable'),
                    dict(epc='epc17-2'),dict(translationRepeat=[2,1,1])]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                neo['validate']({**control,**bad})
    def test_normalization(self):
        s,t,v,m,w=neo['radial_basis']([2,5,11,45])
        z=np.array([.1,-.4,.15,1])
        z/=np.sqrt(z@s@z)
        self.assertAlmostEqual(sum(w(z)),1.)
        np.testing.assert_allclose(s,m(np.ones_like(v)))
        self.assertAlmostEqual(float(z@m(3*v)@z),float(3*w(z)@v))
        np.testing.assert_allclose(np.diag(t),1.5*np.array([2,5,11,45]))
    def test_ewald(self):
        # Ordered site pairs are counted with one half. No self repulsion at R=0.
        v=np.array([.005,.02])
        l=np.eye(3)*10
        x=np.array([[0,0,0],[.9,0,0]])
        c,r=neo['ion_terms'](l,x,np.ones(2),[0,1],v)
        np.testing.assert_allclose(c[0],4*np.pi*v/1000)
        np.testing.assert_allclose(r[0,0],0.,atol=1e-14)
        expected=-erfc(.9/np.sqrt(2*(v[0]+v[1])))/.9
        self.assertAlmostEqual(r[0,1,0,1],expected)
        x[0]+=l[1]
        a,b=neo['ion_terms'](l,x,np.ones(2),[0,1],v)
        np.testing.assert_allclose(a,c)
        np.testing.assert_allclose(b,r)
    def test_ghost_budget(self):
        s=dict(kind='crystalStudy',cores=1,memoryMB=1024,maxSeconds=200,request=copy.deepcopy(source))
        with self.assertRaisesRegex(ValueError,'budget'):gateway['desktop'](s)
        with self.assertRaises(ValueError):gateway['calculate']({'kind':'../x'})
    def test_saved(self):
        db=json.loads((root/'examples/materials-gallery.json').read_text(encoding='utf8'))
        r=db['periodic-neo']['result']
        self.assertAlmostEqual(r['deltaGapMeV'],1000*(r['D']['gapEV']-r['H']['gapEV']))
        self.assertLess(r['D']['sites'][0]['rmsA'],r['H']['sites'][0]['rmsA'])
        for k in ('H','D'):
            self.assertAlmostEqual(r[k]['sites'][0]['normalization'],1.)
            self.assertGreater(r[k]['densityChangeL1'],0.)
            self.assertLess(r[k]['trace'][-1]['residualHa'],10*r['settings']['toleranceHa'])
        self.assertLess(r['D']['energyHa'],r['H']['energyHa'])

if __name__=='__main__':unittest.main()
