"""Run with the PySCF Python using -I -B tests/bands_test.py -v."""
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

root=Path(__file__).resolve().parents[1]
bands=runpy.run_path(str(root/'bridge'/'bands.py'))
input_job=json.loads((root/'examples'/'diamond-bands.json').read_text(encoding='utf-8'))


class FixedCellReuse(unittest.TestCase):
    class Cell:
        calls=0
        def nao_nr(self):
            return 2
        def pbc_eval_gto(self,eval_name,coords,comp,kpts,**kwargs):
            import numpy as np
            self.calls+=1
            return [np.full((len(coords),2),self.calls,order='F') for _ in kpts]

    def setUp(self):
        import numpy as np
        active=patch.dict(os.environ,AETHER_PBC_AO_CACHE='1')
        active.start()
        self.addCleanup(active.stop)
        self.cell=self.Cell()
        self.grid=np.arange(24,dtype=float).reshape(8,3)
        self.kpts=np.array([[0.,0.,0.],[.1,.2,.3]])

    def call(self,deriv=0,**kw):
        return self.cell.pbc_eval_gto('GTOval_sph_deriv'+str(deriv),self.grid,
                                      (1,4,10)[deriv],self.kpts,**kw)

    def test_exact_key_and_ownership(self):
        import numpy as np
        with bands['_fixed_cell_ao'](self.cell,256) as stats:
            x=self.call()
            x[0][:]=0
            x.pop()
            mask=np.full((1,2),255,dtype=np.uint8)
            y=self.call(non0tab=mask)
            self.assertEqual(len(y),2)
            self.assertTrue(y[0].flags.f_contiguous)
            np.testing.assert_array_equal(y[0],1)
            mask[0,0]=97
            self.call(non0tab=mask)
            self.call(non0tab=mask.copy())
            self.call(1)
            self.kpts=self.kpts[::-1]
            self.call()
            self.grid[0,0]=np.nextafter(0.,1.)
            self.call()
            self.assertEqual(stats['hits'],2)
            self.assertEqual(stats['entries'],5)
            self.assertEqual(self.cell.calls,5)
        self.assertNotIn('pbc_eval_gto',vars(self.cell))
        self.call()
        self.assertEqual(self.cell.calls,6)

    def test_budget_and_disabled_paths(self):
        for options in (dict(spare_mb=0),dict(enabled=False),dict(spare_mb=.0001)):
            with bands['_fixed_cell_ao'](self.cell,256,**options) as stats:
                self.call()
                self.call()
                self.assertEqual(stats['bytes'],0)
        with patch.dict(os.environ,AETHER_PBC_AO_CACHE='0'):
            with bands['_fixed_cell_ao'](self.cell,256) as stats:
                self.call()
                self.call()
                self.assertEqual(stats['entries'],0)
        self.assertEqual(self.cell.calls,8)

    def test_direct_fallback_and_exception_cleanup(self):
        with self.assertRaises(TimeoutError):
            with bands['_fixed_cell_ao'](self.cell,256) as stats:
                for _ in range(2):
                    self.call(2)
                    self.call(cutoff=1.e-12)
                    self.call(out=self.grid)
                self.assertEqual(stats['entries'],0)
                self.call()
                raise TimeoutError
        self.assertNotIn('pbc_eval_gto',vars(self.cell))
        self.assertEqual(self.cell.calls,7)
        with bands['_fixed_cell_ao'](self.cell,256) as stats:
            self.call()
            self.assertEqual(stats['hits'],0)


class Bands(unittest.TestCase):
    def test_path_working_space(self):
        p=bands['validate'](input_job)
        def size(**opts):
            return bands['plan']({**p,**opts},8,[39]*3)['pathBatch']
        self.assertEqual(size(),9)
        self.assertEqual(size(path=[]),0)
        self.assertEqual(size(pathSteps=2),5)
        self.assertEqual(size(pathSteps=30,memoryMB=2048),16)
        self.assertEqual(size(memoryMB=512),8)
        self.assertEqual(size(xc='pbe'),8)
        self.assertEqual(size(xc='pbe',memoryMB=2048),9)
        self.assertEqual(size(xc='hse06',memoryMB=2048),8)
        end_gamma=[p['path'][0],p['path'][2],p['path'][1]]
        self.assertEqual(size(path=end_gamma),8)

    def test_large_cell_plan(self):
        x=dict(input_job,cell=[[10,0,0],[0,10,0],[0,0,10]],mesh=[1,1,1],
               path=[],cores=1,pdos=False,integration='pair-grid',memoryMB=8192,
               atoms=[dict(el='C',x=i*2,y=k*2,z=l*2)
                      for i in range(5) for k in range(5) for l in range(5)])
        p=bands['validate'](x)
        pair=bands['plan'](p,500,[149]*3)
        self.assertTrue(pair['fits'])
        self.assertFalse(bands['plan'](dict(p,integration='fft'),500,[149]*3)['fits'])
        self.assertFalse(bands['plan'](dict(p,memoryMB=256),500,[149]*3)['fits'])
        self.assertTrue(bands['plan'](p,2050,[149]*3)['fits'])
        self.assertFalse(bands['plan'](p,10000,[149]*3)['fits'])
        self.assertTrue(bands['plan'](dict(p,pdos=True),1000,[149]*3)['fits'])
        for bad in (dict(mesh=[1,2,1]),dict(xc='hse06'),dict(path=input_job['path'])):
            with self.assertRaises(ValueError):
                bands['validate']({**x,**bad})

    @unittest.skipUnless(os.environ.get('AETHER_BANDS_SMOKE')=='1','Set AETHER_BANDS_SMOKE=1 to run periodic SCF')
    def test_pair_grid(self):
        x=dict(input_job,path=[],mesh=[1,1,1],cores=1)
        a=bands['calculate'](dict(x,integration='fft'))
        b=bands['calculate'](dict(x,integration='pair-grid'))
        self.assertAlmostEqual(a['energyHa'],b['energyHa'],delta=.002)
        self.assertAlmostEqual(a['gapEV'],b['gapEV'],delta=.025)

    def test_domain(self):
        validate=bands['validate']
        self.assertTrue(validate(input_job)['pdos'])
        for bad in (dict(xc='HF'),dict(cell=[[1,0,0],[0,1,0],[0,0,-1]]),
                    dict(atoms=[input_job['atoms'][0],dict(el='C',x=0,y=1.7835,z=1.7835)]),
                    dict(pathSteps=-1),dict(mesh=[5,5,0]),dict(memoryMB=True),dict(precision=float('nan')),
                    dict(integration='bad'),dict(integration='multigrid'),dict(integration='multigrid',xc='pbe',path=[]),
                    dict(extra=True),dict(basis='../test'),dict(path=[{'label':'x','k':[1,1,1]}])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                validate({**input_job,**bad})

    def test_cubature(self):
        import numpy as np
        m=runpy.run_path(str(root/'tools/isotope_gap.py'))
        cov=np.array([[.4,.15,.02],[.15,.7,.07],[.02,.07,.5]])
        mean=np.array([.56,-.34,.72])
        x=m['sigma_points'](mean,cov)
        np.testing.assert_allclose(x.mean(axis=0),mean,atol=1e-14)
        np.testing.assert_allclose(np.cov(x.T,bias=True),cov,atol=1e-14)
        spec=json.loads((root/'examples/lih-isotope-gap.json').read_text())
        self.assertEqual(bands['validate'](spec['bulk'])['integration'],'multigrid')
        with self.assertRaises(ValueError):m['run'](spec,0)
        with self.assertRaises(ValueError):m['run']({**spec,'site':1})

    def test_path(self):
        path=bands['interpolate'](input_job['path'],4)
        self.assertEqual(len(path),9)
        self.assertEqual(path[4],{'label':'Γ','k':[0,0,0]})
        self.assertEqual(path[5]['k'],[.125,0,.125])

    def test_edges(self):
        def summary(a,b):
            return bands['explain']([dict(k=0,energiesEV=a),dict(k=1,energiesEV=b)],1)
        self.assertTrue(summary([0,2],[-1,1])['indirect'])
        self.assertFalse(summary([0,2],[0,1])['indirect'])
        self.assertFalse(summary([0,2],[-1,2])['indirect'])
        overlap=summary([1,2],[-1,0])
        self.assertTrue(overlap['metallic'])
        self.assertEqual(overlap['gapEV'],0)
        self.assertEqual(overlap['signedGapEV'],-1)

    def test_projection(self):
        import numpy as np
        s=np.array([[1,.2j],[-.2j,1]])
        lam,u=np.linalg.eigh(s)
        c=(u/np.sqrt(lam))@u.conj().T
        w=bands['lowdin'](s,c,[(0,1),(1,2)])
        np.testing.assert_allclose(w,np.eye(2),atol=1e-14)
        with self.assertRaises(ValueError):
            bands['lowdin'](s,c*2,[(0,1),(1,2)])

    @unittest.skipUnless(os.environ.get('AETHER_BANDS_SMOKE')=='1','Set AETHER_BANDS_SMOKE=1 to run periodic SCF')
    def test_diamond(self):
        result=bands['calculate'](input_job)
        check_diamond(self,result)


def check_diamond(t,r):
    t.assertTrue(r['converged'])
    t.assertEqual(len(r['points']),8)
    t.assertEqual(len(r['path']),9)
    t.assertEqual(r['edgeIndex'],4)
    t.assertAlmostEqual(r['energyHa'],-11.2408341,places=5)
    t.assertAlmostEqual(r['meshGapEV'],6.22574,delta=.005)
    t.assertGreater(r['gapEV'],0)
    t.assertLessEqual(r['gapEV'],r['meshGapEV'])
    t.assertLessEqual(r['gapEV'],r['directGapEV'])
    t.assertGreater(r['fermiEV'],r['vbmEV'])
    for p in r['points']+r['path']:
        t.assertEqual(len(p['weights']),8)
        for weights in p['weights']:
            t.assertEqual(len(weights),2)
            t.assertAlmostEqual(sum(weights),1.,places=6)
    for i in range(8):
        t.assertAlmostEqual(r['path'][4]['energiesEV'][i],r['points'][0]['energiesEV'][i],places=4)


if __name__=='__main__':
    unittest.main()
