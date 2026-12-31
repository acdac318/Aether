"""Synthetic local Study checks. No PySCF, database, jobs or external inputs."""
import copy
import math
import runpy
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
API = runpy.run_path(str(ROOT/'bridge'/'study_api.py'))
CHECKS = API['_checks']()
GOALS = API['module']('research_goals')


def sample():
    # One electron, two bands. Unequal time-reversal weights. The occupations
    # define the levels analytically, independently of the electronic solver.
    width = .02
    mesh = [3,1,1]
    q = dict(kind='periodicNEO',smearingHa=width,sites=[1],bands=dict(mesh=mesh,
        cell=[[3,0,0],[0,3,0],[0,0,3]],atoms=[dict(el='H',x=0,y=0,z=0)]))
    r = dict(kind='periodicNEO',format='aether.periodic-neo.v1',converged=True,
        settings=copy.deepcopy(q),electronCount=1,occupationModel='fermi-dirac',
        physicalConvergence='unresolved',mesh=mesh.copy(),inequivalentK=2,kWeights=[1/3,2/3])
    for i,label in enumerate(('clamped','H','D')):
        mu = -.1 + i/100
        points = []
        entropy = 0.
        for k in (0,1/3,-1/3):
            occ = [1.,.25] if k else [.375,.125]
            levels = [(mu+width*math.log(2/f-1))*27.211386245981 for f in occ]
            points.append(dict(k=[k,0,0],occupations=occ,energiesEV=levels,representativeIndex=int(k!=0)))
            entropy -= sum(f*math.log(f/2)+(2-f)*math.log1p(-f/2) for f in occ)/3
        energy = -.5 + i/1000
        step = dict(energyHa=energy,freeEnergyHa=energy-width*entropy,entropyKb=entropy,
                    chemicalPotentialHa=mu,occupationElectrons=1.)
        step['residualHa'] = 0.
        sites = [] if not i else [dict(atom=1,normalization=1.,rmsA=.1)]
        r[label] = dict(step,electrons=1.,points=points,trace=[step.copy(),step.copy()],
                        sites=sites,nuclearResidualHa=0.)
    r['deltaFreeEnergyHa'] = r['D']['freeEnergyHa']-r['H']['freeEnergyHa']
    return q,r


class PeriodicMetalStudy(unittest.TestCase):
    def test_study_metrics_and_readback(self):
        q,r = sample()
        CHECKS['preflight'](q)
        self.assertEqual(CHECKS['rejection'](q,r),'')
        self.assertEqual(API['rejection'](q,r),'')
        metrics = API['extract'](r)
        self.assertEqual(metrics['deltaFreeEnergyHa'], r['deltaFreeEnergyHa'])
        self.assertEqual(metrics['H.entropyKb'], r['H']['entropyKb'])
        self.assertEqual(metrics['D.chemicalPotentialHa'], r['D']['chemicalPotentialHa'])
        self.assertNotIn('deltaGapMeV',metrics)
        digest = API['digest']
        def read_record():
            row = dict(id='a',status='complete',input=q,inputHash=digest(q),versions={},
                       method=q['kind'],result=r,digest=digest(r),metrics=API['extract'](r),error='')
            raw = API['_pack_job'](API['encode'](row))
            return API['Study']._verified_job('a',digest([q,{}]),'complete',raw)
        self.assertEqual(read_record()['metrics'],metrics)
        r['D']['points'][0]['occupations'].reverse()
        with self.assertRaises(ValueError):
            read_record()  # Numerical audit still fails after new record digests.

    def test_reject_inconsistent_quantities(self):
        for path,value in [
            (('H','sites',0,'normalization'),.9), (('D','nuclearResidualHa'),.01),
            (('clamped','trace',1,'residualHa'),.01), (('D','sites',0,'atom'),3),
            (('electronCount',),2), (('kWeights',),[2/3,1/3]), (('settings','smearingHa'),.01),
            (('deltaFreeEnergyHa',),0.), (('deltaGapMeV',),0.), (('D','gapEV'),1.),
            (('clamped','points',1,'k'),[0,0,0]), (('clamped','electrons'),1.01),
            (('H','trace',0,'freeEnergyHa'),0.), (('D','trace',0,'occupationElectrons'),.9),
            (('H','points',0,'occupations'),[.25,.25]), (('D','points',0,'energiesEV',0),0.),
        ]:
            with self.subTest(path=path):
                q,r = sample()
                payload = r
                for key in path[:-1]:
                    payload = payload[key]
                payload[path[-1]] = value
                self.assertTrue(CHECKS['rejection'](q,r))
                self.assertTrue(API['rejection'](q,r))

    def test_recompute_chemical_potential_and_entropy(self):
        for key in ('chemicalPotentialHa','entropyKb'):
            q,r = sample()
            for entry in [r['clamped'],*r['clamped']['trace']]:
                entry[key] += .001
                entry['freeEnergyHa'] = entry['energyHa']-q['smearingHa']*entry['entropyKb']
            self.assertTrue(CHECKS['rejection'](q,r))

    def test_require_explicit_positive_width_and_no_gap_analysis(self):
        q,r = sample()
        for width in (None,False,True,0,-.1,math.inf,math.nan):
            with self.assertRaises(CHECKS['PreflightError']):
                CHECKS['preflight'](dict(q,smearingHa=width))
        for options in (dict(edgeMesh=[3,1,1]),dict(optimization={}),dict(gradient=True)):
            with self.assertRaises(CHECKS['PreflightError']):
                CHECKS['preflight'](dict(q,**options))
        with self.assertRaisesRegex(ValueError,'insulating'):
            GOALS['compile_goal'](dict(goal='Calculate H/D band gap shift',job=q),{})
        out = GOALS['research_output']('periodic',dict(result=r,input=q,metrics=API['extract'](r)))
        self.assertEqual(out['status'],'withheld')
        del q['smearingHa']
        self.assertTrue(CHECKS['rejection'](q,r))
        self.assertTrue(API['rejection'](q,r))

    def test_legacy_payload(self):
        q = dict(kind='periodicNEO')
        r = dict(kind='periodicNEO',converged=True,H=dict(energyHa=-1.,gapEV=1.),
                 D=dict(energyHa=-1.1,gapEV=1.5),deltaGapMeV=500.)
        self.assertFalse(CHECKS['rejection'](q,r))
        self.assertFalse(API['rejection'](q,r))
        self.assertNotIn('deltaFreeEnergyHa',API['extract'](r))
        del r['D']['gapEV']
        self.assertTrue(CHECKS['rejection'](q,r))
        self.assertTrue(API['rejection'](q,r))


if __name__=='__main__':
    unittest.main()
