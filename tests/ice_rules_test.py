"""Topology only for ice. Potential checks use isolated molecules and a gas dimer."""
from pathlib import Path
import runpy
import unittest

import numpy as np
bridge=Path(__file__).resolve().parents[1]/'bridge'
ice=runpy.run_path(str(bridge/'ice_rules.py'))
water=runpy.run_path(str(bridge/'water_models.py'))


class Structures(unittest.TestCase):
    def test_graph(self):
        for phase in ('Ic','Ih','XI','Isd'):
            for k in range(4):
                x=ice['calculate'](dict(kind='iceRules',phase=phase,index=k if phase=='Ic' else 0,seed=k))
                n=len(x['sites'])//2
                self.assertEqual(len(x['atoms']),3*n)
                self.assertEqual(len(x['links']),2*n)
                p=water['waters_from_geometry'](x)
                d=np.linalg.norm(p[:,1:]-p[:,:1],axis=2)
                np.testing.assert_allclose(d,.98,atol=1e-13)
                # Every oxygen has four tetrahedrally separated edges, even
                # where two periodic images share the same atom index.
                for i in range(1,n+1):
                    rays=np.array([v['displacementA'] for v in x['links'] if v['donor']==i]
                                 +[(-np.array(v['displacementA'])).tolist() for v in x['links'] if v['acceptor']==i])
                    np.testing.assert_allclose(rays@rays.T/(6.35**2*3/16),(4*np.eye(4)-1)/3,atol=1e-13)
                if phase=='Ic':
                    self.assertEqual(x['orientations'],90)
                    self.assertEqual(x['symmetryOrder'],192)
                    self.assertEqual(sorted(c['multiplicity'] for c in x['classes']),[6,12,24,48])

    def test_polar_symmetry(self):
        x=ice['calculate'](dict(kind='iceRules',phase='XI'))
        xyz=water['waters_from_geometry'](x)
        sums=(xyz[:,1:]-xyz[:,:1]).sum(axis=(0,1))
        self.assertGreater(sums[2],0.)
        np.testing.assert_allclose(sums[:2],0,atol=1e-12)
        for group in (xyz[:,0],xyz[:,1:].reshape(-1,3)):
            f=group@np.linalg.inv(x['cell'])
            for g in (f*[-1,1,1],f*[1,-1,1]+[0,1/3,.5],f+[.5,.5,0]):
                v=f[None,:,:]-g[:,None,:]
                d=np.linalg.norm(v-np.rint(v),axis=-1)
                self.assertLess(float(d.min(axis=1).max()),1e-10)

    def test_inputs(self):
        for q in (dict(phase='Ic',index=4),dict(phase='Isd',stack='ABAB'),dict(gro='')):
            with self.assertRaises(ValueError):ice['calculate'](dict(q,kind='iceRules'))
        labels=['OW','HW1','HW2']
        xyz=[[.98,0,0],[.078,0,0],[.98,.098,0]]
        text='Synthetic single water\n3\n'+''.join(
            f"{1:5d}{'SOL':<5}{a:>5}{j:5d}{v[0]:8.3f}{v[1]:8.3f}{v[2]:8.3f}\n"
            for j,(a,v) in enumerate(zip(labels,xyz),1))+'1 1 1\n'
        p=ice['calculate'](dict(kind='iceRules',gro=text))
        self.assertAlmostEqual(p['atoms'][1]['x'],10.78,places=10)


class AnalyticalControls(unittest.TestCase):
    def test_unrelated_gas_dimer(self):
        # Noncrystalline, deliberately arbitrary orientations.
        x=water['rigidify']([[[0,0,0],[1,0,0],[0,1,0]],[[3.7,1.,2.],[3.1,1.3,1.5],[3.,1.,3.]]])
        for model in water['PARAMS']:
            energy=lambda x,**kw:water['energy'](x,model=model,**kw)['energyKJmol']
            self.assertEqual(energy(x[:1]),0.)
            self.assertAlmostEqual(energy(x),energy(x[::-1]),places=10)
            a=np.diag([14.,15.,12.])
            y=x.copy()
            y[1]+=a[1]
            self.assertAlmostEqual(energy(x,cell=a,alpha=.4),energy(y,cell=a,alpha=.32),places=5)
            with self.assertRaises(ValueError):energy(1.05*x)

    def test_integral(self):
        run=water['integrate']
        z=run(np.linspace(0,1,5),np.arange(5),np.eye(5))
        self.assertAlmostEqual(z['deltaFreeEnergyKJmol'],2.)
        self.assertAlmostEqual(z['statisticalSEKJmol']**2,14/64)
        self.assertAlmostEqual(z['trapezoidRefinementKJmol'],0.)
        z=run([1,1.5,2],[5,5,5],coordinate='mass')
        self.assertAlmostEqual(z['deltaFreeEnergyKJmol'],-5*np.log(2))
        z=run([1,2],[1.5*300*water['R_KJ']]*2,coordinate='mass',temperature=300,sites=1)
        self.assertAlmostEqual(z['deltaFreeEnergyKJmol'],0.)
        with self.assertRaises(ValueError):run([0,1],[1,2],[[-1,0],[0,0]])


if __name__=='__main__':unittest.main()
