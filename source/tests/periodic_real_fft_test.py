"""Independent full reciprocal-space reference for the dense periodic fields."""
from pathlib import Path
import unittest
import runpy
import numpy as np
from scipy import fft

neo = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'periodic_neo.py'))
half = neo['_real_spectrum']


class DenseRealFields(unittest.TestCase):
    def test_bloch_density_and_adjoint(self):
        rng=np.random.default_rng(159)
        weights=np.array([.2,.4,.4])
        for n in (2,3,4):
            def sample(shape):
                return rng.standard_normal(shape)+1j*rng.standard_normal(shape)
            # Test the imaginary channels with unequal k weights and
            # genuinely complex, non-contiguous samples and occupied MOs.
            a=sample((3,n,173)).transpose(0,2,1)
            occ=np.linalg.qr(sample((3,n,n)))[0][:,:,:n-1]
            field=rng.standard_normal(173)
            dm=2*occ@occ.conj().transpose(0,2,1)
            pairs=neo['_BlochPairs'](a,weights,lambda:None)
            size=neo['_bloch_pair_bytes'](3,173,n,8<<20)
            self.assertEqual(size,0 if n==2 else pairs.rows.nbytes+pairs.bound.nbytes)
            actual=pairs.density(dm,a,occ)
            ref=2*(weights@np.sum(abs(a@occ)**2,axis=2))
            np.testing.assert_allclose(actual,ref,rtol=3e-14,atol=2e-14)
            m=pairs.matrix(field)
            direct=a.conj().transpose(0,2,1)@(a*field[None,:,None])
            np.testing.assert_allclose(m,direct,rtol=3e-14,atol=8e-14)
            self.assertAlmostEqual(np.dot(field,actual),
                np.einsum('k,kij,kji->',weights,m,dm).real,delta=1e-12)

    def test_bloch_cancellation_and_budget(self):
        # A nearly dark grid row loses its amplitude if evaluated as a
        # difference of order-one pair products. It must be reevaluated.
        ao=np.tile(np.array([1.,1.-1.e-9],complex),(2,8200,1))
        occ=np.tile(np.array([[1.],[-1.]],complex)/np.sqrt(2),(2,1,1))
        weights=np.array([.5,.5])
        pairs=neo['_BlochPairs'](ao,weights,lambda:None)
        dm=2*occ@occ.conj().transpose(0,2,1)
        rho=pairs.density(dm,ao,occ)
        self.assertTrue(np.all(rho>0))
        np.testing.assert_allclose(rho,1.e-18,rtol=1e-6,atol=0)
        budget=neo['_bloch_pair_bytes']
        self.assertEqual(budget(2,8200,2,1<<20),0)
        self.assertEqual(budget(100,100000,4,8<<30),0)
        self.assertEqual(budget(2,100,5,1<<30),0)

    def test_bloch_population(self):
        rng=np.random.default_rng(148)
        def complex_samples(n,m):
            return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
        a=complex_samples(203,7)
        for m in (1,2,3,6):
            occ=complex_samples(7,7)[:,:m]
            for block in (a,a[::2],np.asfortranarray(a)):
                ref=np.sum(abs(block@occ)**2,axis=1)
                np.testing.assert_array_equal(neo['_bloch_population'](block,occ),ref)

    def test_bloch_two_sites_against_dense_fields(self):
        # Three k points retain a genuinely complex time-reversal pair.
        job=dict(kind='periodicNEO',sites=[1,2],cores=1,toleranceHa=1.e-10,
                 bands=dict(atoms=[dict(el='H',x=0,y=0,z=z) for z in (0,.98092008)],
                            cell=(np.eye(3)*3.25).tolist(),basis='gth-szv',
                            precision=1.e-4,mesh=[3,1,1]))
        run=neo['calculate']
        fast=run(job)
        ref=run(dict(job,radialMode='dense',gammaKernel='reference'))
        self.assertEqual(fast['acceleration']['isotopeSeedHits'],1)
        self.assertNotIn('blochPairBytes',fast['acceleration'])
        self.assertNotIn('blochPairBytes',ref['acceleration'])
        self.assertEqual(fast['acceleration']['stationaryMap']['hits'],0)
        self.assertEqual(fast['radialField']['mode'],'stream')
        self.assertEqual(ref['acceleration']['isotopeSeedHits'],0)
        self.assertNotIn('radialField',ref)
        self.assertEqual(fast['fftMesh'],ref['fftMesh'])
        for iso in ('clamped','H','D'):
            a,b=fast[iso],ref[iso]
            self.assertAlmostEqual(a['energyHa'],b['energyHa'],delta=1e-10)
            self.assertAlmostEqual(a['gapEV'],b['gapEV'],delta=1e-9)
            np.testing.assert_allclose([p['energiesEV'] for p in a['points']],
                                       [p['energiesEV'] for p in b['points']],rtol=0,atol=1e-9)
            for x,y in zip(a['sites'],b['sites'],strict=True):
                self.assertAlmostEqual(x['rmsA'],y['rmsA'],delta=1e-10)
        self.assertAlmostEqual(fast['deltaGapMeV'],ref['deltaGapMeV'],delta=1e-6)

    def test_radial_and_hartree(self):
        shape=(13,9,11)
        k=np.stack(np.meshgrid(*(np.fft.fftfreq(n)*n for n in shape),indexing='ij'),axis=-1)
        g=k @ np.array([[1.,-.3,.1],[0.,1.,-.1],[.5,0.,1.]])
        g2=np.einsum('...i,...i->...',g,g)
        coul=4*np.pi/np.where(g2>0,g2,np.inf)
        v=np.exp(-1j*(g@np.array([1.,.4,-1.23])))*coul
        for var in (.001,.01,.1,1.):
            ref=fft.ifftn(v*np.expm1(-.5*var*g2)).real
            small=half(v.ravel(),shape)*np.expm1(-.5*var*half(g2.ravel(),shape))
            np.testing.assert_allclose(fft.irfftn(small,s=shape),ref,rtol=0.,atol=3.e-16)
        rho=np.random.default_rng(127).random(shape)
        actual=fft.irfftn(fft.rfftn(rho)*half(coul,shape),s=shape)
        np.testing.assert_allclose(actual,fft.ifftn(fft.fftn(rho)*coul).real,rtol=0.,atol=2.e-15)

    def test_reject_asymmetry_including_coordinate_planes(self):
        shape=(5,7,9)
        for index in np.ndindex(2,2,2):
            v=np.ones(shape,complex)
            v[index]+=1.e-30j
            self.assertIsNone(half(v,shape))
        x=np.ones(shape)
        x[3,0,0]=np.nextafter(1.,0.)
        self.assertIsNone(half(x,shape))


if __name__=='__main__':
    unittest.main()
