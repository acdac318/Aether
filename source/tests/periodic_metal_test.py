"""End-to-end CPU regression at deliberately small k meshes. No reference targets."""
from pathlib import Path
import math
import runpy
import unittest
import warnings

import numpy as np
from scipy.special import xlogy

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
api=runpy.run_path(str(root/'bridge/study_api.py'))


def primitive():
    cell=1.5*(np.ones((3,3))-2*np.eye(3))
    xyz=np.vstack([np.zeros(3),1.5*np.eye(3)]).tolist()
    atoms=[dict(el=el,x=x,y=y,z=z) for el,(x,y,z) in zip('SHHH',xyz)]
    return dict(kind='periodicNEO',sites=[2,3,4],cores=1,maxSeconds=180,memoryMB=768,
                smearingHa=.02,toleranceHa=1.e-8,
                bands=dict(kind='bands',atoms=atoms,cell=cell.tolist(),mesh=[3,1,1],
                           basis='gth-szv',pseudo='gth-pade',xc='lda,vwn',precision=1.e-6))


class MetallicCell(unittest.TestCase):
    def test_api_and_restrictions(self):
        job=primitive()
        for overrides in [dict(smearingHa=x) for x in [0.,-1.,math.inf,math.nan,True,None,'0.02']]+[
                dict(edgeMesh=[3,1,1]),dict(gradient=True),dict(optimization={}),
                dict(electronicSolver='subset'),dict(gammaKernel='stream'),dict(device='opencl'),
                dict(translationRepeat=[1,1,1]),dict(symmetry='rocksalt'),dict(bareHydrogen=True)]:
            with self.subTest(overrides=overrides),self.assertRaises(ValueError):
                neo['validate']({**job,**overrides})
        with self.assertRaisesRegex(ValueError,'single-rank'):
            neo['calculate'](job,comm=object())
        job.pop('smearingHa')
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='Electron number 9 and spin 0')
            with self.assertRaisesRegex(ValueError,'insulating filling'):
                neo['calculate'](job)

    def test_nine_electrons_and_paired_nuclei(self):
        q=primitive()
        r=neo['calculate'](q)
        self.assertEqual(api['rejection'](q,r),'')
        self.assertEqual(r['kWeights'],[1/3,2/3])
        self.assertEqual(r['electronCount'],9)
        self.assertNotIn('deltaGapMeV',r)
        self.assertEqual(r['physicalConvergence'],'unresolved')
        for key in ('clamped','H','D'):
            a=r[key]
            self.assertNotIn('gapEV',a)
            self.assertEqual([p['representativeIndex'] for p in a['points']],[0,1,1])
            levels=np.array([p['energiesEV'] for p in a['points']])/neo['HA_EV']
            occ=np.array([p['occupations'] for p in a['points']])
            self.assertGreater(abs(occ[0].sum()-9),1.e-4)
            self.assertLess(abs(occ.sum()/3-9),1.e-10)
            self.assertLess(abs(a['electrons']-9),.002)
            # Plain full-mesh bisection independent of the solver.
            l,h=levels.min()-1,levels.max()+1
            for _ in range(90):
                mu=.5*(l+h)
                f=1/(1+np.exp((levels-mu)/q['smearingHa']))
                if f.sum()*2/3>9:h=mu
                else:l=mu
            np.testing.assert_allclose(occ,2*f,atol=1.e-10,rtol=0)
            self.assertAlmostEqual(mu,a['chemicalPotentialHa'],places=11)
            S=-2*np.sum(xlogy(f,f)+xlogy(1-f,1-f))/3
            self.assertAlmostEqual(S,a['entropyKb'],places=10)
            self.assertAlmostEqual(a['freeEnergyHa'],a['energyHa']-q['smearingHa']*S,places=10)
            self.assertLess(abs(a['trace'][-2]['freeEnergyHa']-a['freeEnergyHa']),q['toleranceHa'])
            self.assertLess(a['trace'][-1]['residualHa'],10*q['toleranceHa'])
            if key!='clamped':
                self.assertEqual(len(a['sites']),3)
                self.assertLess(a['nuclearResidualHa'],1.e-8)
                self.assertGreater(a['densityChangeL1'],0.)
                for site in a['sites']:
                    self.assertAlmostEqual(site['normalization'],1.,places=8)
        self.assertEqual(r['deltaFreeEnergyHa'],r['D']['freeEnergyHa']-r['H']['freeEnergyHa'])
        self.assertNotEqual(r['D']['sites'][0]['rmsA'],r['H']['sites'][0]['rmsA'])
        r['H']['points'][2]['representativeIndex']=0
        self.assertTrue(api['rejection'](q,r))


if __name__=='__main__':
    unittest.main()
