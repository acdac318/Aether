"""Parity checks for the small-Gamma AO pair projection."""
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest

import numpy as np

fixtures=runpy.run_path(str(Path(__file__).with_name('periodic_gamma_test.py')))
Pairs=fixtures['neo']['_GammaPairs']


class GammaPairs(unittest.TestCase):
    def test_coulomb_and_dual_maps(self):
        rng=np.random.default_rng(108)
        grid=(9,11,13)
        ng,nb,dv=np.prod(grid),4,.036
        rank=3
        factors=SimpleNamespace(x=rng.normal(size=(grid[0],nb,rank)),
                                y=rng.normal(size=(nb,grid[1],rank)),
                                z=rng.normal(size=(nb,rank,grid[2])))
        raw=np.einsum('xim,iym,imz->xyzi',factors.x,factors.y,factors.z).reshape(ng,nb)
        transform=np.linalg.qr(rng.normal(size=(nb,nb)))[0]
        ao=raw@transform
        coef=rng.normal(size=(nb,2))*.15
        d=coef@coef.T
        rho=np.einsum('ip,pq,iq->i',ao,d,ao)
        g=np.meshgrid(*(np.fft.fftfreq(n) for n in grid),indexing='ij')
        kernel=1/(1+sum(v**2 for v in g))
        kernel[0,0,0]=0.
        j=np.fft.ifftn(np.fft.fftn(rho.reshape(grid))*kernel).real.ravel()
        fields=rng.normal(size=(2,5,ng))
        def project(_,fg):
            return fields@np.fft.irfftn(fg,s=grid,axes=(0,1,2)).ravel()*dv
        def xc(name,x,spin,deriv):
            return x*.5,[x]
        z=rng.normal(size=10)
        expected=dv*ao.T@((j+rho+z@fields.reshape(10,ng))[:,None]*ao)
        for a,f,t in ((raw,factors,transform),(ao,None,None)):
            pairs=Pairs(a,grid,dv,kernel[:,:,:7],SimpleNamespace(project=project),
                        2,5,lambda:None,f,t)
            r,v,e,u=pairs.evaluate(d,xc,True)
            np.testing.assert_allclose(r,rho,atol=1e-12,rtol=1e-13)
            np.testing.assert_allclose(u,(fields@rho).ravel()*dv,atol=1e-12,rtol=1e-13)
            np.testing.assert_allclose(e,.5*dv*rho@(rho+j),rtol=1e-13)
            np.testing.assert_allclose(pairs.matrix(v+pairs.u@z),expected,atol=1e-11,rtol=1e-13)

    def test_periodic_hydrogen(self):
        for bare in (False,True):
            job=dict(fixtures['hydrogen']((1,1,1)),bareHydrogen=bare)
            old=fixtures['run'](dict(job,gammaKernel='reference'))
            opt=fixtures['run'](job)
            self.assertEqual(opt['acceleration']['gammaKernel'],'projected-pairs')
            fixtures['compare'](old,opt)


if __name__=='__main__':
    unittest.main()
