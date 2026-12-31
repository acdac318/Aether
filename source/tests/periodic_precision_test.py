"""Numerical checks. Set AETHER_NEO_GRADIENT=1 for complete periodic H/D SCFs."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import json
from pathlib import Path
import copy
import runpy
import unittest
import numpy as np

root=Path(__file__).resolve().parents[1]
def module(name):return runpy.run_path(str(root/'bridge'/f'{name}.py'))
epc=module('periodic_epc')
neo=module('periodic_neo')
forces=module('periodic_gradient')
sym=module('cubic_grid')
def source(name):return json.loads((root/'examples'/f'periodic-{name}.json').read_text('utf-8'))

class Precision(unittest.TestCase):
    def test_shared_cartesian_derivatives(self):
        # Deliberately complex k points. Build a full dT/dS + dAO
        # contraction separately for every Cartesian component.
        rng=np.random.default_rng(160)
        def samples(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
        n=4
        grid=(3,3,3)
        count=np.prod(grid)
        k=samples((2,3)).real
        weights=np.array([1/3,2/3])
        ao=samples((2,count,n))
        deriv=samples((2,3,count,n))
        x=samples((2,n,n))
        ipt,ips=samples((2,2,3,n,n))
        calls=[]
        class Cell:
            vol=10.
            def nao_nr(self):return n
            def aoslice_by_atom(self):return np.array([[0,0,0,1],[0,0,1,4]])
            def pbc_intor(self,op,comp,kpts):
                calls.append(op)
                return {'int1e_ipkin':ipt,'int1e_ipovlp':ips}[op]
        def evaluate(cell,k,grid,info,derivatives):
            self.assertTrue(derivatives)
            calls.append('ao')
            yield from deriv
        cell=Cell()
        states=[]
        expected=[]
        for m in (1,2,3):
            c=samples((2,n,m))
            eps=samples((2,m)).real
            potential=rng.normal(size=count)
            grad=rng.normal(size=(2,3))
            states.append((grad.copy(),c,eps,potential))
            for i,wt in enumerate(weights):
                col=x[i]@c[i]
                for j in range(3):
                    for atom,sl in enumerate((slice(0,1),slice(1,4))):
                        for t in range(m):
                            u=col[:,t]
                            dpsi=deriv[i,j,:,sl]@u[sl]
                            val=np.vdot(ao[i]@c[i,:,t],potential*dpsi)*cell.vol/count
                            val+=np.vdot(u[sl],(eps[i,t]*ips[i,j,sl]-ipt[i,j,sl])@u)
                            grad[atom,j]+=4*wt*val.real
            expected.append(grad)
        forces['add_basis'](cell,k,weights,ao,grid,None,dict(evaluate=evaluate),x,states,lambda:None)
        self.assertEqual(calls,['int1e_ipkin','int1e_ipovlp','ao'])
        for (actual,*_),ref in zip(states,expected):
            np.testing.assert_allclose(actual,ref,rtol=2e-14,atol=5e-13)

    def test_radial_force_shells(self):
        # Exactly equal norms can share a radial evaluation, nearby ones cannot.
        grid=(5,7,3)
        lattice=np.diag([8.,9.,10.])
        g=np.stack(np.meshgrid(*[np.fft.fftfreq(n)*n for n in grid],indexing='ij'),axis=-1)
        gv=g.reshape(-1,3)@(2*np.pi*np.linalg.inv(lattice))
        g2=np.einsum('ij,ij->i',gv,gv)
        centers=np.array([[0.,.15,0.],[.2,0.,1.5]])
        rho=np.random.default_rng(42).random(len(gv))
        args=(lattice,centers,np.ones(2),[0,1],np.array([.01,.02]),
              np.array([[.4,.6],[.7,.3]]),gv,grid,np.exp(-1j*(centers@gv.T)),np.ones((2,len(gv))),rho)
        direct=forces['radial_force'](*args)
        actual=forces['radial_force'](*args,density_g=np.fft.ifftn(rho.reshape(grid)).ravel(),
                                       shells=np.unique(g2,return_inverse=True))
        np.testing.assert_allclose(actual,direct,rtol=1e-13,atol=1e-15)

    def test_functional(self):
        for name in ('epc17-1','epc17-2'):
            t=np.geomspace(1e-10,100,35)
            e,d=epc['functional'](t,name)
            self.assertTrue(np.all(e<0))
            h=t*1e-5
            fd=(epc['functional'](t+h,name)[0]-epc['functional'](t-h,name)[0])/(2*h)
            np.testing.assert_allclose(d,fd,rtol=1e-7,atol=1e-10)

    def test_periodic_spline(self):
        grid=(9,11,13)
        filt=epc['prefilter'](grid)
        x=np.indices(grid).reshape(3,-1).T/grid
        a=np.sin(x[:,1]*2*np.pi)
        self.assertLess(np.max(abs(epc['interpolate'](x,grid)[0]@filt(a)-a)),1e-12)
        u=np.array([[.5,-.1,.2],[0.,.999,1.]])
        p,dp=epc['interpolate'](u,grid)
        b=np.array([.333,.78])
        self.assertAlmostEqual(b@(p@filt(a)),a@filt(p.T@b),places=11)
        h=1e-6
        for axis in range(3):
            def value(t):return epc['interpolate'](u+t*np.eye(3)[axis],grid)[0]@filt(a)
            np.testing.assert_allclose(dp(filt(a))[:,axis],(value(h)-value(-h))/(2*h),atol=2e-8)

    def test_repeated_spline_nodes(self):
        grid=(11,13,15)
        rng=np.random.default_rng(161)
        # A single ulp must not be rounded away when building the node table.
        u=rng.random((101,3))
        u[0]=np.nextafter(u[1],1.)
        sample=np.tile(u,(100,1))
        coeff=rng.standard_normal(np.prod(grid))
        dense,dense_dp=epc['interpolate'](u,grid)
        packed,packed_dp=epc['interpolate'](sample,grid)
        np.testing.assert_array_equal(packed@coeff,np.tile(dense@coeff,100))
        np.testing.assert_array_equal(packed_dp(coeff),np.tile(dense_dp(coeff),(100,1)))

    def test_epc_gradient_only(self):
        grid=(9,11,13)
        rng=np.random.default_rng(161)
        obj=object.__new__(epc['EPC'])
        obj.inv=np.linalg.inv(np.array([[4.,0.,0.],[.6,5.,0.],[0.,-.8,6.]]))
        obj.maps=[epc['interpolate'](rng.normal(size=(25,3)),grid) for _ in range(2)]
        obj.w=rng.uniform(size=25)
        obj.phi=rng.normal(size=(25,4))
        obj.dv=1./(np.linalg.det(obj.inv)*np.prod(grid))
        filt=epc['prefilter'](grid)
        coeffs=rng.normal(size=(2,4))
        for model in ('epc17-1','epc17-2','aether-epc-x'):
            obj.model=model
            obj.filter=filt
            obj.begin(rng.uniform(size=np.prod(grid)),dict(ratio=2.))
            reference=obj.finish(coeffs,gradient=True)[2]
            obj.filter=lambda _:self.fail('Gradient-only path repeated the electronic projection')
            np.testing.assert_array_equal(obj.gradient(coeffs),reference)

    def test_group(self):
        b=source('rocksalt')['bands']
        class Cell:
            def lattice_vectors(self):return np.array(b['cell'])
            def atom_coords(self):return np.array([[0,0,0],[2.04,0,0]])
        cell=Cell()
        grid=(13,)*3
        mesh=[16]*3
        keys,average=sym['projectors'](cell,grid,np.indices(mesh).reshape(3,-1).T/16,mesh)
        self.assertEqual(len(set(keys)),145)
        x=np.random.default_rng(7).random(13**3)
        a=average(x)
        np.testing.assert_allclose(a,average(a),atol=1e-14)
        self.assertAlmostEqual(x.mean(),a.mean(),places=14)
        with self.assertRaises(ValueError):sym['group'](cell.lattice_vectors(),cell.atom_coords()*.99)
        with self.assertRaises(ValueError):neo['validate'](dict(source('rocksalt'),gradient=True))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Set AETHER_NEO_GRADIENT for SCF')
    def test_displaced_cells(self):
        for key in ('epc','neo'):
            job=source(key)
            job.update(gradient=True,toleranceHa=1e-10)
            axis='z' if key=='epc' else 'x'
            if key=='neo':
                job['bands']['mesh']=[1]*3
                job['bands']['atoms'][1]['x']-=.2
            calc=neo['calculate']
            ref=calc(job)
            self.assertTrue(ref['acceleration']['sharedGradientPass'])
            h=.00015
            def shift(s):
                j=copy.deepcopy(job)
                j['bands']['atoms'][1][axis]+=s*neo['BOHR_A']
                return calc(dict(j,gradient=False))
            plus,minus=shift(h),shift(-h)
            for iso in ('clamped','H','D'):
                analytic=ref[iso]['gradientHaBohr'][1]['xyz'.index(axis)]
                fd=(plus[iso]['energyHa']-minus[iso]['energyHa'])/(2*h)
                residual=ref[iso]['translationResidualHaBohr']
                print(json.dumps(dict(system=key,isotope=iso,analytic=analytic,central=fd,
                                      difference=analytic-fd,translationResidual=residual)),flush=True)
                self.assertLess(abs(analytic-fd),1e-6)
                self.assertLess(residual,1e-6)

if __name__=='__main__':unittest.main()
