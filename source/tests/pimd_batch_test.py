"""Independent checks on the equilibrium path and all-site monitor."""
from pathlib import Path
import math
import runpy
import unittest
import numpy as np
from scipy.spatial import cKDTree

bridge=Path(__file__).resolve().parents[1]/'bridge'
atom=runpy.run_path(str(bridge/'atom_pimd.py'))
path=runpy.run_path(str(bridge/'nuclear_path.py'))


class BatchedPIMD(unittest.TestCase):
    def test_grid_reuse_is_reweighted_and_does_not_alias_outputs(self):
        cache=path['_cached_grid']
        cache.cache_clear()
        c=[.3,-.6,3.,0.,0.]
        def ref(temp,coefficients=c,mass=1.,radius=1.6,n=600):
            return path['reference'](coefficients,path['MASS']*mass,path['KB']*temp,radius,n)
        x,p,report=ref(80.)
        original=x.copy()
        x[:]=0.
        p[:]=0.
        report['levelsEV'][0]=0.
        fresh,weighted,hot=ref(650.)
        self.assertEqual(cache.cache_info().hits,1)
        np.testing.assert_array_equal(fresh,original)
        self.assertGreater(hot['energyEV'],report['energyEV'])
        self.assertAlmostEqual(weighted.sum(),1.,places=12)
        self.assertGreater(hot['levelsEV'][0],0.)
        ref(80.,mass=2.)
        ref(80.,radius=1.9)
        ref(80.,n=1201)
        ref(80.,coefficients=[.3,-.6,3.,0.,1.])
        self.assertEqual(cache.cache_info().misses,5)
        cache.cache_clear()
        self.assertEqual(ref(650.)[2],hot)

    def test_finite_bead_energy_from_cyclic_matrix(self):
        # Independent explicit spring matrix, including the repeated edge at P=2.
        c=[.3,-.6,3.,0.,0.]
        for p in (1,2,3,8,17,32):
            D=np.eye(p)-np.roll(np.eye(p),1,axis=1)
            for mass in (1.007825,2.014102,3.01605):
                for temp in (75,300,1200):
                    kt=path['KB']*temp
                    q=path['HBAR']*math.sqrt(6/(mass*path['MASS']))
                    result=path['_harmonic_beads'](c,q,kt,p,.35)
                    matrix=np.eye(p)+(p*kt/q)**2*D.T@D
                    thermal=kt*np.trace(np.linalg.solve(matrix,np.eye(p)))
                    self.assertAlmostEqual(result['energyEV'],.27+thermal,places=13)
                    self.assertAlmostEqual(result['meanA'],.1,places=15)
                    self.assertAlmostEqual(result['rmsA'],math.sqrt(.01+thermal/6.),places=13)
                    self.assertAlmostEqual(result['sampledMinusFiniteEV'],.08-thermal,places=13)
                    self.assertLess(result['discretizationEV'],0.)

    def test_blocking_keeps_replicas_separate(self):
        history=np.zeros((35,3,2))
        history[:,:,0]=np.arange(35.)[:,None]+np.array([3.,7.,13.])
        history[:,:,1]=np.array([-3.,0.,9.])
        stats=path['_blocking'](history,2,71,.125)
        self.assertEqual(stats['frameSpacingFs'],.5)
        self.assertEqual([r['blockFrames'] for r in stats['withinReplica']],[2,4,8])
        for row in stats['withinReplica']:
            length=row['blockFrames']//2
            b=35//length
            self.assertEqual(row['blocksPerReplica'],b)
            self.assertEqual(row['excludedFramesPerReplica'],71-2*length*b)
            self.assertEqual(row['centroidSEA'],0.)
            self.assertAlmostEqual(row['energySEEV'],length*math.sqrt((b+1)/36),places=12)

    def test_repeated_materials_requests(self):
        router=runpy.run_path(str(bridge/'materials_study.py'))
        job=dict(kind='nuclearPath',steps=200,burnIn=10,beads=3,replicas=2,
                 massesU=[1.007825],temperatureK=150)
        initial=router['calculate'](job)
        other=dict(job,temperatureK=400,seed=161)
        repeated=router['calculate'](other)
        self.assertEqual(router['_nuclear_driver'].cache_info().hits,1)
        self.assertNotEqual(initial['states'],repeated['states'])
        self.assertEqual(repeated['states'],path['calculate'](other)['states'])

    def test_trees_wrapping_ties_and_chunk_boundaries(self):
        rng=np.random.default_rng(203)
        for n in (9,12,37,64):
            for box in (None,np.array([7.,10.,11.])):
                frames=rng.normal(size=(51,n,3))*10
                frames[0]=0
                frames[1]=0
                frames[1,:,0]=np.arange(n)*.25
                monitor=atom['SiteMonitor'](dict(beads=17,replicas=3),n,box)
                dist,peer=monitor._batch_contacts(frames)
                for i,x in enumerate(frames):
                    pts=x if box is None else (x%box)%box
                    d,idx=cKDTree(pts,boxsize=box).query(pts,k=2,workers=1)
                    np.testing.assert_allclose(dist[i],d[:,1],rtol=2e-15,atol=0)
                    np.testing.assert_array_equal(peer[i],np.where(idx[:,0]==np.arange(n),idx[:,1],idx[:,0]))
                monitor.contacts(6,frames[2:])
                near=monitor.worst()['closestPair']
                f=near['replica']*17+near['bead']+2
                self.assertEqual(near['neighbor'],int(peer[f,near['atom']]))
                self.assertEqual(near['distanceA'],float(dist[2:].min()))
                guarded=atom['SiteMonitor'](dict(beads=17,replicas=3,safety={'minContactA':.01}),n,box)
                with self.assertRaisesRegex(ValueError,'minContactA'):
                    guarded.contacts(4,frames)

    def test_morse_orientation_and_periodic_crossing(self):
        x=np.array([[[.1,0,0],[4.1,0,0]],[[1.,1.,1.],[.25,.8,1.1]]])
        box=np.array([5.,5.,5.])
        for bond in ([0,1],[1,0]):
            spec=dict(type='morse',bonds=[bond],depthEV=4.,alphaInvA=2.,reA=.95)
            calc=atom['PairForces'](spec,box,2**26)
            _,f=calc(x)
            np.testing.assert_array_equal(f.sum(axis=1),0.)
            eps=1.e-5
            for axis in range(3):
                delta=np.zeros_like(x)
                delta[:,0,axis]=eps
                fd=(calc(x-delta)[0]-calc(x+delta)[0])/(2*eps)
                np.testing.assert_allclose(f[:,0,axis],fd,rtol=0,atol=3.e-8)
            with self.assertRaisesRegex(ValueError,'Coincident atoms'):
                calc(np.zeros_like(x))

    def test_sample_histogram_keeps_all_tail_frames(self):
        # Independent scalar-axis FFT calculation with the original sampling cadence.
        for p in (1,11,32):
            j=dict(beads=p,replicas=3,steps=203,burnIn=19,dtFs=.125,frictionFs=9.)
            c=[.01,.02,2.,-.01,.12]
            kt=path['KB']*300
            m=path['MASS']*2.014102
            h=j['dtFs']
            bins=np.linspace(-1.6,1.6,122)
            rng=np.random.default_rng(213)
            x=np.zeros((3,p))
            v=rng.normal(size=x.shape)*math.sqrt(p*kt/m)
            w=2*p*kt/path['HBAR']*np.sin(np.pi*np.fft.rfftfreq(p))
            cosine=np.cos(w*h)
            sine=np.sinc(w*h/np.pi)*h
            damp=np.exp(-np.maximum(2*w,1/j['frictionFs'])*h)
            thermal=np.sqrt((1-damp**2)*p*kt/m)
            force=lambda x:-c[1]-x*(2*c[2]+x*(3*c[3]+4*c[4]*x))
            hist=np.zeros(121)
            for step in range(j['steps']+j['burnIn']):
                v+=force(x)*(.5*h/m)
                a,b,g=np.fft.rfft(np.stack((x,v,rng.normal(size=x.shape))))
                b=b*damp+thermal*g
                x,v=np.fft.irfft(np.stack((a*cosine+sine*b,b*cosine-w**2*sine*a)),n=p)
                v+=force(x)*(.5*h/m)
                if step>=j['burnIn'] and step%4==0:
                    hist+=np.histogram(x,bins)[0]
            other=np.random.default_rng(213)
            density,stats=path['sample'](c,m,kt,j,bins,other,math.inf)
            np.testing.assert_array_equal(density,hist/(hist.sum()*np.diff(bins)))
            self.assertEqual(stats['framesPerReplica']*p*3,hist.sum())
            self.assertEqual(other.random(),rng.random())

    def test_harmonic_reference_with_offset(self):
        job=dict(kind='nuclearPath',potentialEV=[.3,-.6,3.,0.,0.],beads=5,
                 replicas=2,steps=202,burnIn=23,temperatureK=300)
        result=path['calculate'](job)
        self.assertEqual(result['physicalConvergence'],'unresolved')
        for state in result['states']:
            r=state['reference']
            self.assertAlmostEqual(state['harmonicBeads']['meanA'],.1,places=14)
            first=state['pimd']['blocking']['withinReplica'][0]
            self.assertEqual(first['blocksPerReplica'],state['pimd']['framesPerReplica'])
            self.assertEqual(first['excludedFramesPerReplica'],0)
            gap=path['HBAR']*math.sqrt(6/(path['MASS']*state['massU']))
            exact=.27+gap*(.5+1/math.expm1(gap/(300*path['KB'])))
            self.assertAlmostEqual(r['harmonicLimitEV'],exact,places=14)
            self.assertAlmostEqual(r['harmonicSpacingMeV'],gap*1000,places=11)
            self.assertLess(abs(r['energyEV']-exact),r['gridEnergyChangeEV'])
            self.assertLess(abs(r['splittingMeV']-1000*gap),r['gridSplittingChangeMeV'])
            extrap=r['gridExtrapolation']
            self.assertFalse(extrap['orderVerified'])
            self.assertLess(abs(extrap['energyEV']-exact),1.e-9)
            self.assertLess(abs(extrap['splittingMeV']-1000*gap),2.e-6)


if __name__=='__main__':
    unittest.main()
