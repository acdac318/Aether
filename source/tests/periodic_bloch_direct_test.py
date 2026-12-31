"""Small force-path building blocks, independent of the optimization harness."""
import os, runpy, unittest
from unittest.mock import patch
from pathlib import Path
import numpy as np
d=Path(__file__).resolve().parents[1]
direct=runpy.run_path(str(d/'bridge/bloch_grid.py'))


def reference(f,idx,dims,n,volume):
    work=np.zeros((f.shape[1],n),complex)
    for i,z in enumerate(f.T):
        work[i].real=np.bincount(idx,weights=z.real,minlength=n)
        work[i].imag=np.bincount(idx,weights=z.imag,minlength=n)
    x=direct['fft'].ifftn(work.reshape((-1,*dims)),axes=(1,2,3),overwrite_x=True)
    return x.reshape(-1,n).T*(n/volume)

class Update(unittest.TestCase):
    def test_scattered_aliases_and_private_destination(self):
        rng=np.random.default_rng(16)
        dims=(5,7,9)
        n=np.prod(dims)
        k=rng.integers(0,n,size=n)
        f=rng.normal(size=(n,2))+1j*rng.normal(size=(n,2))
        orig=f.copy()
        ref=reference(f,k,dims,n,39.)
        fn=direct['_samples']
        np.testing.assert_array_equal(fn(f,k,dims,n,39.),ref)
        a=np.full((n,4),3+6j,order='F')
        out=a[:,1:3]
        first=fn(f,k,dims,n,39.,out=out)
        self.assertIs(first,out)
        np.testing.assert_array_equal(out,ref)
        np.testing.assert_array_equal(a[:,[0,3]],np.full((n,2),3+6j))
        ifftn=direct['fft'].ifftn
        def non_overwriting(v,**kwargs):
            return ifftn(v.copy(),**kwargs).copy()
        with patch.object(direct['fft'],'ifftn',non_overwriting):
            np.testing.assert_array_equal(fn(f,k,dims,n,39.,out=out),ref)
        out.setflags(write=False)
        alias=np.asfortranarray(f)
        for unsafe in (out,np.zeros((n,2),complex),a[:,0:1],alias):
            b=unsafe.copy()
            source=unsafe if unsafe is alias else f
            result=fn(source,k,dims,n,39.,out=unsafe)
            self.assertIsNot(result,unsafe)
            np.testing.assert_array_equal(result,ref)
            np.testing.assert_array_equal(unsafe,b)
        np.testing.assert_array_equal(f,orig)

    def test_fixed_cache_and_rejected_step(self):
        from pyscf.pbc import gto
        from pyscf import lib
        with lib.with_omp_threads(1):
            for reverse in (True, False):
                atoms=['Li .03 0 0','H 1.98 .04 -.02']
                if reverse: atoms.reverse()
                c=gto.M(atom=';'.join(atoms),
                        a=[[.05,2.,2.01],[2.03,.01,2.04],[2.05,2.02,-.01]],
                        basis='gth-szv',pseudo='gth-pade',verbose=0)
                dims=(9,11,13)
                k=c.make_kpts([1,3,1],wrap_around=True)[:2]
                info=direct['reciprocal_grid'](c,k,dims,512)
                cache={}
                ao=np.empty((2,np.prod(dims),3),complex)
                x=np.asarray([np.eye(3),np.diag([1.,.7j,1.3])],complex)
                def verify(move,n,check=lambda:None):
                    disp=np.zeros((2,3))
                    disp[0 if reverse else 1]=[move,-.5*move,.25*move]
                    cell=c.set_geom_(c.atom_coords()+disp,unit='Bohr',inplace=False)
                    reps,hits=direct['fixed_samples'](cell,k,dims,info,cache,ao,x,check)
                    self.assertEqual(hits,n)
                    for prior,fresh in zip(reps,direct['coefficients'](cell,k,info),strict=True):
                        for u,v in zip(prior,fresh,strict=True):
                            np.testing.assert_array_equal(u,v)
                    for i,v in enumerate(direct['evaluate'](cell,k,dims,info)):
                        np.testing.assert_array_equal(ao[i],v@x[i])
                verify(0.,0)
                owners=[a for _,a in cache['blochSamples'][3]]
                verify(.021,2)
                for a,(_,b) in zip(owners,cache['blochSamples'][3],strict=True):
                    self.assertIs(a,b)
                verify(0.,2)
                x[1]*=.81
                verify(0.,3)
                def interrupt():
                    interrupt.n+=1
                    if interrupt.n==2:raise TimeoutError
                interrupt.n=0
                with self.assertRaises(TimeoutError):
                    verify(.025,2,interrupt)
                self.assertNotIn('blochSamples',cache)
                verify(-.007,0)

if __name__=='__main__':unittest.main()
