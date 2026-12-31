"""Periodic NEO finite-strain and multi-site adjoint checks."""
import unittest,runpy,json,time,copy
from pathlib import Path

import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
gradient=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
checks=runpy.run_path(str(root/'bridge/study_checks.py'))
study=runpy.run_path(str(root/'bridge/study_api.py'))


def small():
    q=json.loads((root/'examples/periodic-opt.json').read_text())
    q.update(cores=1,sites=[2,1],exponents=[2,4,8,16,32,64,128],toleranceHa=1.e-10)
    q['bands'].update(cell=[[2.65,0.,0.],[.23,2.75,0.],[.05,-.1,2.7]],
                      mesh=[3,1,1],precision=1.e-4)
    q['bands']['atoms'][1]['y']=.07
    q['optimization']['stressStep']=.001
    return q


class StressTests(unittest.TestCase):
    def test_multisite_k_derivative(self):
        q=small()
        q['optimization']=None
        a=neo['calculate'](q)
        b=neo['calculate'](dict(q,radialMode='dense'))
        self.assertEqual(a['mesh'],b['mesh'])
        self.assertEqual(a['inequivalentK'],2)
        self.assertEqual(b['acceleration']['jointInverseSteps'],0)
        for k in ('H','D','clamped'):
            np.testing.assert_allclose(a[k]['gradientHaBohr'],b[k]['gradientHaBohr'],rtol=0.,atol=1.e-10)
            self.assertLess(abs(a[k]['energyHa']-b[k]['energyHa']),1.e-10)
            self.assertLess(abs(a[k]['gapEV']-b[k]['gapEV']),1.e-8)

    def test_reciprocal_projection_preserves_cell_and_isotopes(self):
        q=small()
        q.update(gradient=False,optimization=None,aoMode='reciprocal')
        q['bands']['mesh']=[1,1,1]
        for cell in (np.diag([2.65,2.75,2.7]).tolist(),q['bands']['cell']):
            q['bands']['cell']=cell
            a=neo['calculate'](q)
            b=neo['calculate'](dict(q,radialMode='dense'))
            self.assertEqual(a['aoEvaluation'],'reciprocal')
            self.assertEqual(a['acceleration']['gammaKernel'],'projected-pairs')
            self.assertEqual(b['acceleration']['gammaKernel'],'reference')
            self.assertEqual(a['fftMesh'],b['fftMesh'])
            self.assertTrue(a['converged'] and b['converged'])
            for k in ('clamped','H','D'):
                self.assertLess(abs(a[k]['energyHa']-b[k]['energyHa']),1.e-10)
                self.assertLess(abs(a[k]['electrons']-b[k]['electrons']),1.e-10)
                self.assertLess(abs(a[k]['gapEV']-b[k]['gapEV']),1.e-8)
                for u,v in zip(a[k]['sites'],b[k]['sites'],strict=True):
                    self.assertLess(abs(u['rmsA']-v['rmsA']),1.e-10)

    def test_reject_bad_steps(self):
        for step in (0,True,None,'1e-3',float('nan'),.1):
            q=small()
            q['optimization']['stressStep']=step
            with self.assertRaisesRegex(ValueError,'stressStep'):neo['validate'](q)
            with self.assertRaisesRegex(ValueError,'stressStep'):checks['preflight'](q)
        with self.assertRaisesRegex(ValueError,'stressStep'):
            neo['validate'](dict(small(),epc='epc17-2'))

    def test_stress_and_accounting(self):
        q=small()
        p,b=neo['validate'](q)
        a=np.array(b['cell'])
        frac=np.array([[r[d] for d in 'xyz'] for r in b['atoms']])@np.linalg.inv(a)
        expected=np.array([[1.,2.,3.],[2.,4.,5.],[3.,5.,6.]])
        calls=[]
        def solve(job,cell,start):
            self.assertFalse(job['gradient'])
            self.assertIsNone(job['optimization'])
            xyz=np.array([[r[d] for d in 'xyz'] for r in cell['atoms']])
            x=np.array(cell['cell'])
            np.testing.assert_allclose(frac@x,xyz,atol=2e-14)
            calls.append(start)
            strain=np.linalg.solve(a,x)-np.eye(3)
            energy=(expected*strain).sum()*np.linalg.det(a)/(27.211386245981*160.2176634)
            return dict(converged=True,aoEvaluation='reciprocal',mesh=b['mesh'],fftMesh=job['fftMesh'],
                        **{k:dict(energyHa=float(energy)*i,trace=[{}]*i) for i,k in enumerate(('clamped','H','D'),1)})
        args=(p,b,b['atoms'],[43]*3)
        s=gradient['_cell_stress'](*args,solve,time.perf_counter())
        self.assertEqual(len(calls),24)
        self.assertEqual(len(set(calls)),1)
        self.assertEqual(s['scfCycles'],{'clamped':24,'H':48,'D':72})
        np.testing.assert_allclose(s['tensorGPa']['H'],expected*2,atol=1.e-9)
        self.assertAlmostEqual(s['pressureGPa']['D'],-11.,places=9)
        r=dict(kind='periodicNEO',converged=True,mesh=b['mesh'],fftMesh=[43]*3,stress=s,
               geometry=dict(converged=True),deltaGapMeV=0.,H=dict(energyHa=-1.,gapEV=1.),D=dict(energyHa=-1.,gapEV=1.))
        self.assertEqual(checks['rejection'](q,r),'')
        self.assertAlmostEqual(study['extract'](r)['D.pressureGPa'],-11.,places=9)
        broken=copy.deepcopy(r)
        # Keep all energy differences correct but use the wrong volume.
        stress=broken['stress']
        stress['volumeA3']*=2.
        for key in ('clamped','H','D'):
            for row in stress['estimates']:
                row['tensorGPa'][key]=(np.array(row['tensorGPa'][key])*.5).tolist()
            stress['tensorGPa'][key]=copy.deepcopy(stress['estimates'][-1]['tensorGPa'][key])
            stress['pressureGPa'][key]*=.5
            stress['maxStepDifferenceGPa'][key]*=.5
        self.assertIn('volume',checks['rejection'](q,broken))
        for key in ('clamped','H','D'):
            for invalid in (23,True,24.0,-1):
                broken=copy.deepcopy(r)
                broken['stress']['scfCycles'][key]=invalid
                self.assertIn('cycle count',checks['rejection'](q,broken))
        broken=copy.deepcopy(r)
        broken['stress']['estimates'][1]['energiesHa']['xy']['plus']['H']+=1.
        self.assertIn('derivative',checks['rejection'](q,broken))
        self.assertIn('Incomplete',checks['rejection'](q,dict(r,stress={})))
        with self.assertRaisesRegex(ValueError,'identical'):
            gradient['_cell_stress'](*args,lambda *v:dict(solve(*v),fftMesh=[45]*3),time.perf_counter())
        with self.assertRaises(TimeoutError):
            gradient['_cell_stress'](*args,solve,time.perf_counter()-10000)


if __name__=='__main__':
    unittest.main()
