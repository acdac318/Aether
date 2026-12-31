"""Small synthetic checks. No external target or fixed electronic energy."""
from pathlib import Path
import copy
import runpy
import unittest

import numpy as np
from scipy.linalg import eigh

root = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(root/'bridge/periodic_probes.py'))


def hcell():
    return dict(atoms=[dict(el='H',x=0.,y=0.,z=0.),dict(el='H',x=.84,y=.18,z=.15)],
                basis='gth-szv',pseudo='gth-pade',mesh=[1]*3,cell=np.diag([2.6]*3).tolist(),
                precision=1.e-4,cores=1)


class ProbeTests(unittest.TestCase):
    def test_axis(self):
        def rho(x):
            return np.exp(-30*(x[:,0]-.4)**2)+np.exp(-30*(x[:,0]+.4)**2)
        for i in [64,128]:
            line = api['axis_profile'](rho,[1,0,0],[-1,1],intervals=i)
            a,b,c = line['extrema']
            self.assertAlmostEqual(a['offsetA'],-c['offsetA'],places=10)
            self.assertGreater(b['curvatureA5Inv'],0)
            self.assertEqual([x['kind'] for x in line['extrema']],['maximum','minimum','maximum'])
        atom = dict(atom=1,coefficients=[1.])
        result = dict(converged=True,settings=dict(exponents=[3]),H=dict(sites=[atom]))
        line = api['nuclear_profile'](result,'H',1,[1.,2.,3.],[-1.,1.])
        alpha = 3/api['BOHR_A']**2
        self.assertAlmostEqual(line['extrema'][0]['curvatureA5Inv'],-4*alpha*(2*alpha/np.pi)**1.5,places=9)
        result['settings']['angular'] = {'p':[3.]}
        atom['coefficients'] = [0.,1.,0.,0.]
        line = api['nuclear_profile'](result,'H',1,[1,0,0],[-1,1])
        self.assertEqual(len(line['extrema']),3)
        self.assertGreater(line['extrema'][1]['curvatureA5Inv'],0)
        self.assertAlmostEqual(line['extrema'][0]['offsetA'],-(2*alpha)**-.5,places=9)

    def test_la(self):
        fcc = [[0.,0.,0.],[.5,.5,0.],[0.,.5,.5],[.5,0.,.5]]
        pos = np.vstack([fcc, (np.array(fcc)+.5)%1,
                         np.indices((2,2,2)).reshape(3,-1).T/2+.25])*5.6
        atoms = [dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in zip(['La']*4+['H']*12,pos.tolist())]
        q = dict(hcell(),atoms=atoms,cell=np.diag([5.6]*3).tolist(),
                 basis={'La':'DZVP-MOLOPT-SR-GTH-q11','H':'gth-szv'},
                 pseudo={'La':'gth-pade-q11','H':'gth-pade'})
        c,m = api['element_cell'](q)
        self.assertEqual(c.nelectron,56)
        self.assertGreater(min(m['aoPerSite']),0)
        self.assertEqual(len(m['elements']['La']['basis']['sha256']),64)
        q['atoms'].pop()
        with self.assertRaisesRegex(ValueError,'uniform-background'):
            api['element_cell'](q,charge=1)
        c,m = api['element_cell'](q,charge=1,neutralization='uniform-background')
        self.assertEqual(c.nelectron,54)
        with self.assertRaisesRegex(ValueError,'La'):
            api['element_cell'](q,basis={'La':'gth-dzvp','H':'gth-szv'},spin=1)

    def test_surface(self):
        q = hcell()
        old = copy.deepcopy(q)
        def surface(j):
            cell = np.asarray(j['cell'])
            x = np.array([[a[k] for k in 'xyz'] for a in j['atoms']])
            v = np.linalg.det(cell)
            return dict(converged=True,energyHa=float(.02*(v-18.)**2+.25*np.sum((x[1]-x[0])**2)))
        d = api['derivatives'](q,solver=surface,states=['electronic'],displacements='all',strains='all')
        self.assertEqual(d['geometrySolves'],49)
        np.testing.assert_allclose(d['forceSumHaPerA']['electronic'],0.,atol=1.e-12)
        np.testing.assert_allclose(d['forcesHaPerA']['electronic'][0],[.42,.09,.075],atol=1.e-12)
        self.assertAlmostEqual(d['stress'][5]['fine']['electronic'],.84*.18*.5*api['HA_A3_GPA']/2.6**3,places=7)
        root = api['pressure_root'](q,0.,[.95,1.1],state='electronic',solver=surface)
        self.assertTrue(root['converged'])
        self.assertEqual(q,old)
        def incomplete(j):
            if j==q:
                return surface(j)
            raise TimeoutError('timed out')
        partial = api['derivatives'](q,states=['electronic'],solver=incomplete,strains='all',partial=True)
        self.assertFalse(partial['complete'])
        self.assertEqual(partial['geometrySolves'],1)
        with self.assertRaisesRegex(ValueError,'budget'):
            api['derivatives'](q,states=['electronic'],solver=surface,strains='all',max_solves=10)

    def test_ks_export(self):
        q = hcell()
        log = []
        r = api['ks_probe'](q,tolerance_Ha=1.e-11,export=True,progress=log.append)
        self.assertTrue(r['converged'])
        self.assertEqual(log,r['trace'])
        e = eigh(r['fockHa'][0],r['overlap'][0],eigvals_only=True)*api['HA_EV']
        np.testing.assert_allclose(e,r['energiesEV'][0],rtol=0,atol=1.e-6)
        rr = api['ks_probe'](q,tolerance_Ha=1.e-11,dm0=r['density'])
        self.assertAlmostEqual(r['energyHa'],rr['energyHa'],places=10)
        short = api['ks_probe'](dict(q,maxCycles=1),tolerance_Ha=1.e-11)
        self.assertFalse(short['converged'])
        self.assertEqual(short['reason'],'iteration-limit')
        self.assertNotIn('energyHa',short)
        self.assertEqual(len(short['trace']),1)

    def test_odd_krks(self):
        from scipy.special import expit
        q = hcell()
        q['atoms'].pop()
        q.update(mesh=[3,1,1],cell=np.diag([2.2]*3).tolist(),smearingHa=.02)
        r = api['ks_probe'](q,export=True,tolerance_Ha=1.e-10)
        self.assertTrue(r['converged'])
        self.assertEqual(r['electronCount'],1)
        occ = r['occupations']
        self.assertAlmostEqual(float(occ.sum())/3,1.,places=10)
        self.assertGreater(np.ptp(occ),.1)
        y = (r['chemicalPotentialHa']-r['energiesEV']/api['HA_EV'])/.02
        np.testing.assert_allclose(occ,2*expit(y),rtol=0,atol=1.e-11)
        self.assertAlmostEqual(r['freeEnergyHa'],r['energyHa']-.02*r['entropyKb'],places=13)
        dos = api['metallic_dos'](r,'electronic',np.linspace(-80,80,3201),.2)
        self.assertAlmostEqual(sum(dos['occupiedPerEVCell'])*.05,1.,places=10)
        self.assertLess(r['eigenResidualEV'],1.e-6)
        with self.assertRaisesRegex(ValueError,'parity'):
            api['ks_probe']({k:v for k,v in q.items() if k!='smearingHa'})

    def test_dos(self):
        p = dict(energiesEV=[-1.,2.],occupations=[1.9,.1],representativeIndex=0)
        other = dict(p,representativeIndex=1)
        r = dict(converged=True,occupationModel='fermi-dirac',kWeights=[1/3,2/3],
                 mesh=[3,1,1],electronCount=2,H=dict(points=[p,other,other],chemicalPotentialHa=0.))
        e = np.linspace(-3,4,701)
        dos = api['metallic_dos'](r,'H',e,.1)
        self.assertAlmostEqual(sum(dos['statesPerEVCell'])*.01,4.,places=11)
        self.assertAlmostEqual(sum(dos['occupiedPerEVCell'])*.01,2.,places=11)
        with self.assertRaisesRegex(ValueError,'weights'):
            api['metallic_dos'](dict(r,kWeights=[.5,.5]),'H',e,.1)


if __name__=='__main__':
    unittest.main()
