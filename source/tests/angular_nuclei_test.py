"""Independent checks for periodic s,p,d,f nuclear integrals and corrections."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import fft
from scipy.linalg import eigh

root = Path(__file__).resolve().parents[1]
angular = runpy.run_path(str(root/'bridge/angular_nuclei.py'))
Angular = angular['Angular']
lat = np.array([[6.4,0.,0.],[.6,6.,0.],[.4,.4,6.6]])
q = np.array([1.,1.,2.])
r = np.array([[.2,0.,0.],[.4,.25,1.3],[2.,1.,1.]])
sites = [0,1]


def reciprocal(lattice,grid):
    xyz=np.stack(np.meshgrid(*[np.fft.fftfreq(k)*k for k in grid],indexing='ij'),axis=-1)
    return xyz.reshape(-1,3)@np.linalg.inv(lattice).T*2*np.pi


def energy(co,pa,w):
    return float(np.sum(w*co)+.5*np.einsum('ijab,ia,jb->',pa,w,w))


def coefficients(a,seed=5):
    c=np.random.default_rng(seed).normal(size=(2,a.nao))
    return c/np.sqrt(np.einsum('ia,ab,ib->i',c,a.s,c))[:,None]


class AngularChecks(unittest.TestCase):
    def test_independent_angular_moments(self):
        # Audit code uses Cartesian moments with the Python standard library.
        series=runpy.run_path(str(root/'tools/periodic_series.py'))
        p=dict(exponents=[2,4,8],angular={'p':[1,1.5],'d':[1,2],'f':[1]})
        a=Angular({'s':p['exponents'],**p['angular']})
        self.assertEqual(a.labels,series['angular_basis'](p)[0])
        for c in coefficients(a):
            obs=dict(a.observables(c),atom=1,coefficients=c.tolist())
            self.assertEqual(series['angular_width'](obs,1,p),obs['rmsA'])

    def test_domain_and_pack(self):
        for bad in [{},{'s':[1,1]},{'s':[True]},{'s':[1],'g':[1]},
                    {'s':[2],'f':[1,2,3,4]},{'s':[float('nan')]}]:
            with self.assertRaises(ValueError):
                Angular(bad)
        a=Angular(dict(s=[1,4],p=[2],d=[4],f=[8]))
        c=coefficients(a)[0]
        self.assertEqual(len(a.labels),a.nao)
        self.assertAlmostEqual(a.weights(c)@a.s[a.pair],1.)
        np.testing.assert_allclose(a.matrix(a.T[a.pair]),a.T,atol=1e-14)
        ev,u=eigh(a.T,a.s)
        self.assertTrue(np.all(ev>0))

    def test_fourier_quadrature(self):
        # Direct 3D Gauss-Hermite integration, no analytic AO transforms.
        alpha=2.
        a=Angular(dict(s=[alpha],p=[alpha],d=[alpha],f=[alpha]))
        x,w=np.polynomial.hermite.hermgauss(17)
        w=w*np.exp(x*x)/np.sqrt(2*alpha)
        xyz=np.stack(np.meshgrid(*([x]*3),indexing='ij'),axis=-1).reshape(-1,3)/np.sqrt(2*alpha)
        wt=np.einsum('i,j,k->ijk',w,w,w).ravel()
        gv=np.array([[0.,0.,0.],[1,1,1],[-.5,1.3,1.2],[-1,-1,-1]])
        values=a.eval(xyz)
        i,j=a.pair
        numeric=(np.exp(-1j*gv@xyz.T)*wt)@(values[:,i]*values[:,j])
        np.testing.assert_allclose(numeric,a.form(gv),atol=2e-13)
        np.testing.assert_allclose(np.diag(a.T),np.repeat([1.5,2.5,3.5,4.5],[1,3,5,7])*alpha,atol=1e-12)
        c=coefficients(a)[0]
        rho=wt*(values@c)**2
        obs=a.observables(c)
        self.assertAlmostEqual(sum(obs['angularPopulation'].values()),1.)
        mu=rho@xyz
        fac=angular['BOHR_A']
        cov=(xyz-mu).T@((xyz-mu)*rho[:,None])
        np.testing.assert_allclose(obs['meanOffsetA'],mu*fac,atol=2e-13)
        np.testing.assert_allclose(obs['covarianceA2'],cov*fac**2,atol=2e-13)

    def test_radial_reference(self):
        # Independent analytic s-only image + uniform compensator.
        a=Angular(dict(s=[2,8,32]))
        v=runpy.run_path(str(root/'bridge/periodic_neo.py'))
        s,t,s2,_,weights=v['radial_basis']([2,8,32])
        np.testing.assert_allclose(s,a.s,atol=1e-12)
        np.testing.assert_allclose(t,a.T,atol=1e-12)
        co,pa=v['ion_terms'](lat,r,q,sites,s2)
        b,k=a.ion_terms(lat,r,q,sites)
        c=coefficients(a)
        w=np.stack([a.weights(x) for x in c])
        ref=np.stack([weights(x) for x in c])
        self.assertAlmostEqual(energy(b,k,w),energy(co,pa,ref),places=11)
        grid=(11,15,13)
        g=reciprocal(lat,grid)
        si=np.exp(-1j*r@g.T)
        g2=np.einsum('ij,ij->i',g,g)
        ionic=np.tile(np.exp(-.05*g2),(len(r),1))
        actual=a.delta(g,grid,1.,si,ionic,sites)
        for i in sites:
            ff=ref[i]@np.expm1(-.5*np.outer(s2,g2))
            expected=fft.ifftn((si[i]*ionic[i]*ff).reshape(grid)).real.ravel()
            np.testing.assert_allclose(expected,w[i]@actual[i*a.npair:(i+1)*a.npair],atol=1e-13)

    def test_unsplit_green_function(self):
        # Compare two *smooth* quantum densities at the same sites. The point
        # reference cancels. Sum reciprocal modes without Ewald damping and
        # subtract isolated molecular self integrals evaluated independently.
        a=Angular(dict(s=[1.],p=[1.],d=[1.],f=[1.]))
        lattice=lat*.75
        co,pa=a.ion_terms(lattice,r,q,sites)
        c=coefficients(a)
        w=np.stack([a.weights(x) for x in c])
        z=np.zeros_like(w);z[:,0]=1.
        val=energy(co,pa,w)-energy(co,pa,z)
        gv=reciprocal(lattice,(33,35,33))
        gv=gv[(np.linalg.norm(gv,axis=1)<20)&(np.linalg.norm(gv,axis=1)>0)]
        diff=0.
        for start in range(0,len(gv),1000):
            g=gv[start:start+1000]
            f=a.form(g)
            si=np.exp(-1j*r@g.T)
            def full(x):
                return np.abs(np.sum((x@f.T)*si[:2],axis=0)+q[2]*si[2])**2
            diff+=np.sum((full(w)-full(z))/np.einsum('ij,ij->i',g,g))
        eri=a.mol.intor('int2e')
        free=np.einsum('abcd,ia,ib,ic,id->',eri,c,c,c,c)-2*eri[0,0,0,0]
        ref=2*np.pi/np.linalg.det(lattice)*diff-.5*free
        self.assertAlmostEqual(val,ref,places=9)
        co2,pa2=a.ion_terms(lattice,r,q,sites,eta=1.1)
        np.testing.assert_allclose(co2,co,atol=1e-10)
        np.testing.assert_allclose(pa2,pa,atol=1e-10)
        # A half-lattice separation allows opposite images to reuse
        # transposed integrals. Offsetting either way disables the shortcut.
        unit=np.eye(3)*6
        sym=np.array([[0.,0.,0.],[3.,0.,0.]])
        step=np.array([[0.,0.,0.],[1e-5,0.,0.]])
        fast=a.ion_terms(unit,sym,q[:2],sites)[1]
        plus=a.ion_terms(unit,sym+step,q[:2],sites)[1]
        minus=a.ion_terms(unit,sym-step,q[:2],sites)[1]
        np.testing.assert_allclose(fast,.5*(plus+minus),rtol=0.,atol=1e-10)

    def test_gradient(self):
        a=Angular(dict(s=[2],p=[8],d=[10],f=[20]))
        c=coefficients(a,42)
        w=np.stack([a.weights(x) for x in c])
        grid=(13,15,17)
        g=reciprocal(lat,grid)
        si=np.exp(-1j*r@g.T)
        ionic=np.tile(np.exp(-.05*np.einsum('gi,gi->g',g,g)),(len(r),1))
        dv=abs(np.linalg.det(lat))/len(g)
        rng=np.random.default_rng(42)
        rho=rng.uniform(size=len(g))
        def E(pos):
            co,pa=a.ion_terms(lat,pos,q,sites)
            d=a.delta(g,grid,dv,np.exp(-1j*pos@g.T),ionic,sites)
            return energy(co,pa,w)+dv*np.sum(w.ravel()@d*rho)
        grad=a.gradient(lat,r,q,sites,c,g,grid,dv,si,ionic,rho)
        delta=a.delta(g,grid,dv,si,ionic,sites)
        density_g=fft.ifftn(rho.reshape(grid)).ravel()
        cached=a.gradient(lat,r,q,sites,c,g,grid,dv,si,ionic,rho,
                          delta=delta,density_g=density_g)
        np.testing.assert_allclose(cached,grad,atol=1e-12,rtol=0.)
        for _ in range(2):
            h=3e-5
            dr=rng.normal(size=r.shape)
            dr/=np.linalg.norm(dr)
            analytic=np.sum(grad*dr)
            diff=(E(r+h*dr)-E(r-h*dr))/(2*h)
            np.testing.assert_allclose(analytic,diff,atol=5e-8,rtol=0.)


if __name__=='__main__':unittest.main()
