"""Run with python -B tests/gfn2_xtb_test.py. Native checks require libxtb."""
from pathlib import Path
import json
import os
import runpy
import tempfile
import unittest

for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
root = Path(__file__).resolve().parents[1]
job = json.loads((root/'examples/gfn2-xtb.json').read_bytes())
api = runpy.run_path(str(root/'bridge/gfn2_xtb.py'))
solve = api['calculate']
desktop = runpy.run_path(str(root/'bridge/materials_study.py'))['desktop']


class Inputs(unittest.TestCase):
    def test_settings(self):
        for extra in [dict(cell=[]),dict(executable='x'),dict(temperatureK='300'),
                      dict(multiplicity=2),dict(memoryMB=1),dict(cores=2),dict(maxSeconds=-1),
                      dict(verify='maybe'),dict(stepBohr=0),dict(task='batch',coordinates=[]),
                      dict(task='hessian',coordinates=[dict(atom=3,axis='x')]),
                      dict(task='batch',coordinates=[dict(atom=1,axis='x')]*2)]:
            with self.subTest(extra=extra),self.assertRaises((ValueError,MemoryError)):
                solve(dict(job,**extra))

    def test_limits(self):
        with self.assertRaisesRegex(ValueError,'budget'):
            desktop(dict(kind='crystalStudy',request=job,cores=1,memoryMB=256,maxSeconds=720))

    def test_frame(self):
        rotate=api['_rotate']
        v=[1,-2,4,0,1,-1]
        for a,b in zip(v,rotate(rotate(v),api['_INVERSE'])):
            self.assertAlmostEqual(a,b,places=14)

    def test_sync(self):
        # The source edition installs the bridge directory directly.
        self.assertIn('aether_research = "source/bridge"', (root.parent/'pyproject.toml').read_text('utf8'))
        for name in ['materials_study.py','gfn2_xtb.py','study_api.py']:
            self.assertTrue((root/'bridge'/name).is_file())


@unittest.skipUnless(api['_library_file'](),'Set AETHER_XTB_LIBRARY for numerical tests')
class Native(unittest.TestCase):
    def test_gradient_and_hessian(self):
        r=desktop(dict(kind='crystalStudy',request=job,cores=1,memoryMB=1024,maxSeconds=720))
        self.assertAlmostEqual(r['energyHa'],-5.070364532465,places=7)
        self.assertAlmostEqual(r['gradientHaBohr'][1][1],0.00438900255,places=6)
        for axis in zip(*r['gradientHaBohr']):
            self.assertLess(abs(sum(axis)),1.e-7)
        self.assertLess(abs(sum(r['chargesE'])),1.e-7)
        h=solve(dict(job,task='hessian',verify='all'))
        self.assertEqual((len(h['hessianHaBohr2']),h['restartCount'],h['evaluations']),(9,18,37))
        self.assertLess(h['rawAsymmetryHaBohr2'],1.e-5)
        self.assertLess(max(c['maxGradientErrorHaBohr'] for c in h['restartChecks']),1.e-7)
        c=solve(dict(job,task='hessian',reuse=False,coordinates=[dict(atom=1,axis='y')]))
        self.assertEqual(c['evaluations'],3)
        self.assertAlmostEqual(h['hessianHaBohr2'][4][4],c['hessianHaBohr2'][0][0],places=5)

    def test_finite_difference(self):
        q=dict(job,task='batch',stepBohr=.0005)
        r=solve(q)
        pts=r['points']
        self.assertEqual(len(pts),18)
        for i,(p,m) in enumerate(zip(pts[::2],pts[1::2])):
            g=(p['energyHa']-m['energyHa'])/(2*q['stepBohr'])
            self.assertAlmostEqual(g,r['gradientHaBohr'][i//3][i%3],places=6)
        self.assertEqual(len(r['restartChecks']),2)
        self.assertNotIn('coordinates',job)

    def test_failed_scc(self):
        with self.assertRaisesRegex(RuntimeError,'libxtb'):
            solve(dict(job,maxCycles=1))
        self.assertTrue(solve(job)['converged'])

    def test_study(self):
        study=runpy.run_path(str(root/'bridge/study_api.py'))['Study']
        with tempfile.TemporaryDirectory() as folder:
            a=study('GFN2 test',root=folder,timeout=720)
            r=a.run(job)
            self.assertEqual(r['status'],'complete',r['error'])
            self.assertEqual(r['id'],a.run(job)['id'])
            self.assertEqual(r['versions']['libxtb'],r['result']['library'])
            self.assertAlmostEqual(r['metrics']['energyHa'],-5.070364532465,places=7)


if __name__=='__main__':
    unittest.main()
