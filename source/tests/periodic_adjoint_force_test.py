"""Bilinear Bloch force contraction, including wrap aliases and complex bands."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch
import numpy as np

root = Path(__file__).resolve().parents[1]
grad = runpy.run_path(str(root/'bridge/periodic_gradient.py'))
bloch = runpy.run_path(str(root/'bridge/bloch_grid.py'))


class FourierForce(unittest.TestCase):
    def test_complex_bilinear_sum_and_repeated_indices(self):
        rng = np.random.default_rng(265)
        for grid in ((3,4,5),(5,5,5)):
            size = int(np.prod(grid))
            voxels = np.indices(grid).reshape(3,-1).T
            # Aliases have the same sampled phase and distinct q factors.
            freq = rng.integers(-6,7,(4107 if grid[0]==5 else 72,3))
            freq[1] = freq[0]+grid
            ids = np.ravel_multi_index(freq.T,grid,mode='wrap')
            q = freq@np.array([[.7,.2,0.],[0.,1.,.1],[0.,-.15,1.1]])+[.1,-.2,.31]
            def c(shape):
                return rng.normal(size=shape)+1j*rng.normal(size=shape)
            f = c((len(freq),3))
            phase = np.exp(2j*np.pi*(voxels/np.array(grid))@freq.T)/size
            for n in (1,2):
                coeff = c((3,n))
                proj = c((size,n))
                ref = np.array([np.sum((phase@((-1j*v[:,None])*f))*(proj@coeff.T),axis=0).real
                                for v in q.T])
                out = grad['_adjoint_basis']((q,ids,f),proj,coeff,grid)
                np.testing.assert_allclose(out,ref,rtol=5.e-13,atol=1.e-12)

    def test_pairs_with_cancellation_and_storage_limit(self):
        neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
        nk,ng,n=3,192,3
        rng=np.random.default_rng(268)
        ao=rng.normal(size=(nk,ng,n))+1j*rng.normal(size=(nk,ng,n))
        ao[:,0,:]=0.
        ao[:,1,1]=ao[:,1,0]*(1.+1e-12)
        ao[:,1,2]=0.
        kw=np.array([.25,.25,.5])
        pairs=neo['_BlochPairs'](ao,kw,lambda:None)
        cost=neo['_bloch_pair_bytes']
        size=8*ng*(nk*n*n+1)
        bound=size+48*ng+(2<<20)
        self.assertEqual(cost(nk,ng,n,bound),size)
        self.assertEqual(cost(nk,ng,n,bound-1),0)
        self.assertEqual(cost(nk,ng*2**16,n,2**40),0)
        v=rng.normal(size=ng)
        y=pairs.matrix(v)
        np.testing.assert_allclose(y,ao.conj().transpose(0,2,1)@(ao*v[None,:,None]),
                                   rtol=1e-12,atol=1e-12)
        for m in (1,2):
            occ=rng.normal(size=(nk,n,m))+1j*rng.normal(size=(nk,n,m))
            occ[:,1]=-occ[:,0]
            dm=2*occ@occ.conj().transpose(0,2,1)
            rho=pairs.density(dm,ao,occ)
            ref=sum(2*w*neo['_bloch_population'](a,c) for a,c,w in zip(ao,occ,kw))
            np.testing.assert_allclose(rho,ref,rtol=1e-12,atol=1e-12)
            self.assertTrue(np.all(rho>=0))
            np.testing.assert_allclose(rho[:2],ref[:2],rtol=1e-10,atol=1e-26)
            np.testing.assert_allclose(v@rho,np.einsum('k,kij,kji',kw,dm,y).real,rtol=1e-12,atol=1e-11)

    def test_phases_and_cutoff(self):
        from pyscf.pbc import gto
        cell = gto.Cell()
        cell.atom='Li 0 0 0; H 1.99 .07 -.09'
        cell.basis='gth-szv'
        cell.pseudo='gth-pade'
        cell.a=np.array([[.05,2.,2.01],[2.03,.01,2.04],[2.05,2.02,-.01]])
        cell.verbose=0
        cell.build()
        grid=(9,11,13)
        k=cell.make_kpts([1,3,1],wrap_around=True)[::2]
        info=bloch['reciprocal_grid'](cell,k,grid,512)
        rng=np.random.default_rng(73)
        proj=rng.normal(size=(np.prod(grid),2))+1j*rng.normal(size=(np.prod(grid),2))
        coeff=rng.normal(size=(3,2))+1j*rng.normal(size=(3,2))
        for terms,da in zip(bloch['coefficients'](cell,k,info),
                            bloch['evaluate'](cell,k,grid,info,derivatives=True),strict=True):
            self.assertLess(len(np.unique(terms[1])),len(terms[1]))
            calc=grad['_adjoint_basis'](terms,proj,coeff,grid)
            ref=np.array([np.sum(v*(proj@coeff.T),axis=0).real for v in da])*cell.vol/np.prod(grid)
            np.testing.assert_allclose(calc,ref,rtol=5.e-12,atol=1.e-11)

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'full periodic solver')
    def test_recomputed_forces_and_opt_out(self):
        neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
        q=dict(kind='periodicNEO',cores=1,sites=[2],toleranceHa=1.e-9,
               kineticLattice='overlap',fftMesh=[55]*3,gradient=True,maxCycles=80,
               exponents=[2,4,8,16,32,64,128],memoryMB=1536,
               bands=dict(atoms=[dict(el='Li',x=.01,y=.01,z=0.),dict(el='H',x=2.11,y=.05,z=-.02)],
                          mesh=[1,3,1],cell=[[.03,2.02,2.03],[2.04,-.002,2.06],[2.04,2.06,-.012]],
                          basis='gth-szv',precision=1e-5))
        gm=neo['_gamma_module']('periodic_gradient.py')['add_basis'].__globals__
        hits=[]
        original=gm['_adjoint_basis']
        def count(*args):
            hits.append(1)
            return original(*args)
        with patch.dict(gm,_adjoint_basis=count), patch.dict(os.environ,AETHER_BLOCH_FORCE_PAIRS='auto'):
            with patch.dict(os.environ,AETHER_BLOCH_FORCE_ADJOINT='off'):
                ref=neo['calculate'](q)
            self.assertEqual(hits,[])
            with patch.dict(os.environ,AETHER_BLOCH_FORCE_ADJOINT='auto'):
                out=neo['calculate'](q)
            self.assertEqual(len(hits),6)
            with patch.dict(os.environ,AETHER_BLOCH_FORCE_ADJOINT='off',AETHER_BLOCH_FORCE_PAIRS='off'):
                cold=neo['calculate'](q)
            self.assertNotIn('blochPairBytes',cold['acceleration'])
            self.assertGreater(out['acceleration']['blochPairBytes'],0)
        for key in ('clamped','H','D'):
            self.assertEqual(ref[key]['trace'],out[key]['trace'])
            self.assertLess(abs(cold[key]['energyHa']-out[key]['energyHa']),1.e-10)
            np.testing.assert_allclose(cold[key]['gradientHaBohr'],out[key]['gradientHaBohr'],
                                       atol=1.e-11,rtol=0)
            np.testing.assert_allclose(ref[key]['gradientHaBohr'],out[key]['gradientHaBohr'],
                                       atol=1.e-11,rtol=0)


if __name__=='__main__':
    unittest.main()
