"""Numerical isotope regression including a real Python API call."""
from pathlib import Path
import copy
import runpy
import sys
import unittest
import numpy as np

root=Path(__file__).resolve().parents[1]
# Test this checkout with the package mapping declared in pyproject.toml.
import importlib.util
spec = importlib.util.spec_from_file_location('aether_research', root/'bridge/__init__.py')
module = sys.modules['aether_research'] = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
sys.path.insert(0,str(root/'python/src'))
import aether
from aether_research.isotope_audit import sensitivity, density_check, projected_frequencies


class Audit(unittest.TestCase):
    def test_pair(self):
        job=next(runpy.run_path(str(root/'tools/verify_isotopes.py'))['cases']())[1]
        job.update(kind='NEO-HF')
        del job['gradient']
        before=copy.deepcopy(job)
        result=aether.isotope_density(job,anchor=1,levels=[{'basis':'6-31g'},
            {'nuclearBasis':{'s':[1.957,8.734,16.010,31.997,55.0],'p':[9.438,13.795,24.028,42.0],
                             'd':[10.524,19.016,35.0]}}])
        self.assertEqual(job,before)
        records=result['pairs']
        self.assertEqual(len(records),3)
        self.assertEqual(result['sensitivity']['physicalConvergence'],'unresolved')
        self.assertIn('basis',result['sensitivity']['refine'])
        for r in records:
            for iso in ['H','D']:
                for p in r[iso]['sites']:
                    w=p['principalAxes']
                    self.assertTrue(all(np.diff(w['sigmaA'])<=0))
                    u=np.asarray(w['directionsXYZ'])
                    np.testing.assert_allclose(u.T@np.diag(np.square(w['sigmaA']))@u,p['covarianceA2'],atol=1.e-11)
                    self.assertLess(max(p['quadrature'].values()),1.e-8)
            self.assertLess(r['DminusH'][0]['bondSigmaA'],0)
        self.assertTrue(sensitivity(records,1.)['sampledStepsWithinTarget'])
        with self.assertRaises(ValueError):sensitivity([records[0],records[2]],1.e-4)
        with self.assertRaises(ValueError):sensitivity(records,np.nan)
        with self.assertRaises(ValueError):aether.isotope_density(dict(job,kind='NEO-DFT'),anchor=1)
        p=copy.deepcopy(records[0]['H']['sites'][0])
        p['densityAO'][0][0]+=1.e-3
        with self.assertRaises(ValueError):density_check(p)

    def test_projector(self):
        h=np.zeros((2,2,3,3))
        h[:,:,2,2]=np.array([[1,-1],[-1,1]])
        x=np.array([[0,0,-1],[0,0,1]])
        wh=projected_frequencies(x,h,[1,1])
        wd=projected_frequencies(x,h,[2,2])
        self.assertEqual(len(wh),1)
        self.assertAlmostEqual(wh[0]/wd[0],2**.5)
        with self.assertRaises(ValueError):projected_frequencies(x,h,[0,1])


if __name__=='__main__':unittest.main()
