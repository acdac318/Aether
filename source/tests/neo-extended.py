"""Numerical checks for Aether's extended NEO implementation. No network, CPU PySCF only."""
from pathlib import Path
import os
import runpy
import unittest

for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from pyscf import fci, lib
lib.num_threads(1)
bridge = Path(__file__).resolve().parents[1] / 'bridge'
mc = runpy.run_path(str(bridge/'multicomponent.py'))
calculate = runpy.run_path(str(bridge/'theory.py'))['calculate']


def job(xyz, ids, **options):
    return dict(atoms=[dict(el=a,x=x,y=y,z=z) for a,x,y,z in xyz],
                nuclei=[dict(atom=abs(i),isotope='H' if i>0 else 'D') for i in ids],**options)


class ExtendedNEO(unittest.TestCase):
    def test_product_action_against_spin1(self):
        # Synthetic 4e/4o singlet + two distinguishable nuclear spaces of dimension 2 each.
        # Include all symmetry-allowed matrix elements. This also exercises the open-shell
        # determinants whose alpha-beta symmetric combination can have quintet contamination.
        rng = np.random.default_rng(140)
        def sym(n):
            a = rng.standard_normal((n,n))
            return .5*(a+a.T)
        n,k = 4,2
        h = sym(n)
        l = np.stack([sym(n) for _ in range(6)])
        v = np.einsum('aij,akl->ijkl',l,l)
        he,t,q = mc['_electronic'](h,v,k)
        op = fci.direct_spin1
        absorbed = op.absorb_h1e(h,v,n,(k,k),.5)
        def validate(x):
            vec = x.reshape(6,6).copy()
            self.assertLess(np.linalg.norm(fci.spin_op.contract_ss(vec,n,(k,k))),1e-10)
            return op.contract_2e(absorbed,vec,n,(k,k)).ravel()
        d = q.toarray()
        self.assertEqual(d.shape,(36,20))
        np.testing.assert_allclose(d.T@d,np.eye(20),atol=1e-12)
        actual = np.column_stack([validate(x) for x in d.T])
        np.testing.assert_allclose(d@he,actual,atol=1e-11)
        ep = [np.einsum('aij,akl->ijkl',l,[sym(2) for _ in range(6)]) for _ in range(2)]
        hp = sym(4)
        apply,diag = mc['_product_operator'](he,t,q,hp,ep)
        vector = rng.standard_normal(len(diag))
        psi = vector.reshape(20,4)
        expected = he@psi+psi@hp.T
        for j in range(2):
            for i in range(2):
                for a in range(2):
                    for z in range(2):
                        ops = [slice(None),i,j]
                        ops[a+1] = z
                        vec = (d@psi.reshape(20,2,2)[tuple(ops)]).reshape(6,6)
                        contraction = op.contract_1e(ep[a][:,:,(i,j)[a],z],vec,n,(k,k))
                        expected[:,2*i+j] -= d.T@contraction.ravel()
        np.testing.assert_allclose(apply(vector),expected.ravel(),atol=1e-11)
        matrix = np.array([apply(x) for x in np.eye(len(diag))])
        np.testing.assert_allclose(diag,matrix.diagonal(),atol=1e-12)
        exact = mc['_lowest'](apply,diag,4,80,dense=True)[0]
        iterative = mc['_lowest'](apply,diag,4,80)[0]
        np.testing.assert_allclose(iterative,exact,atol=1e-10,rtol=0)

    def test_epc_variational_derivatives(self):
        rng = np.random.default_rng(55)
        e,p = rng.normal(size=(600,4)),rng.normal(size=(600,2))
        grid = (np.ones(600)/600,e,p)
        de,dp = .5*np.eye(4),.25*np.eye(2)
        fn = mc['_epc17']
        value,ve,vp,_ = fn(grid,de,dp)
        rho = np.sum(e**2,axis=1)*np.sum(p**2,axis=1)/8
        self.assertAlmostEqual(value,-np.mean(rho/(2.35-2.4*np.sqrt(rho)+6.6*rho)),places=12)
        for i,v in enumerate([ve,vp]):
            a = rng.normal(size=v.shape)
            a += a.T
            delta = 1e-6
            def energy(length):
                dm = [de,dp]
                dm[i] = dm[i] + length*a
                return fn(grid,*dm)[0]
            num = (energy(delta)-energy(-delta))/(2*delta)
            self.assertAlmostEqual(float(np.sum(a*v)),num,places=8)
        x = np.logspace(-7,1,50)
        phi = mc['_epc17_functional']
        def slope(y):
            return y*phi(y*y)[1]
        num = (slope(x+1e-8)-slope(x-1e-8))/(2e-8)
        np.testing.assert_allclose(phi(x*x,True)[1],num,atol=1e-8)

    def test_general_singlet(self):
        water = [('O',0,0,0),('H',0,.757,.586),('H',0,-.757,.586)]
        r = calculate(job(water,[2],kind='NEO-FCI',basis='sto-3g',roots=3),True)
        self.assertEqual(r['determinantProducts'],4508)
        self.assertEqual(r['electrons'],10)
        self.assertEqual(r['solver'],'block-Davidson')
        self.assertAlmostEqual(r['energyHa'],-74.97482431697,places=8)
        self.assertLess(r['residualHa'],1e-8)
        self.assertLess(r['correlationHa'],0)
        self.assertTrue(0<r['nuclei'][0]['purity']<=1+1e-12)

    def test_adiabatic_kernel(self):
        # Differentiate both independently evaluated potentials. Vary a real electronic
        # singlet transition density and a normalized proton transition simultaneously.
        rng = np.random.default_rng(511)
        e,p = rng.normal(size=(750,5)),rng.normal(size=(750,3))
        grid = np.ones(750)/750,e,p
        o,v = np.eye(5)[:,:2],np.eye(5)[:,2:]
        u = np.eye(3)
        ee,ep,pp = mc['_epc_kernel'](grid,o,v,u)
        de = 2*o@o.T
        dp = u[:,:1]@u[:,:1].T
        direction = rng.standard_normal(8)
        electronic = o@direction[:6].reshape(2,3)@v.T/np.sqrt(2)
        proton = .5*u[:,:1]@direction[None,6:]@u[:,1:].T
        def project(dt):
            a = de+dt*(electronic+electronic.T)
            b = dp+dt*(proton+proton.T)
            _,ve,vp,_ = mc['_epc17'](grid,a,b)
            return np.r_[np.sqrt(2)*(o.T@ve@v).ravel(),u[:,0]@vp@u[:,1:]]
        slope = (project(1e-7)-project(-1e-7))/2e-7
        np.testing.assert_allclose(np.block([[ee,ep],[ep.T,pp]])@direction,slope,atol=1e-8)

    def test_two_nuclear_labels(self):
        h3 = [('H',0,0,0),('H',0,0,.87),('H',0,.75344,.435)]
        one = calculate(job(h3,[2,-3],kind='NEO-FCI',charge=1),True)
        two = calculate(job(h3,[-3,2],kind='NEO-FCI',charge=1),True)
        self.assertEqual(one['determinantProducts'],3174)
        self.assertAlmostEqual(one['energyHa'],two['energyHa'],places=9)
        for a,b in zip(one['nuclei'],two['nuclei'][::-1]):
            self.assertAlmostEqual(a['normalization'],1,places=8)
            self.assertAlmostEqual(a['rmsA'],b['rmsA'],places=8)
            self.assertAlmostEqual(sum(a['naturalOccupations']),1,places=8)

    def test_dft(self):
        h2 = [('H',0,0,0),('H',0,0,.74)]
        r = calculate(job(h2,[2],kind='NEO-TDDFT',roots=6),True)
        self.assertAlmostEqual(r['energyHa'],-1.14138574866,places=8)
        self.assertLess(r['residualHa'],1e-8)
        self.assertEqual(len(r['states']),6)
        self.assertTrue(all(x['excitationEV']>0 and x['oscillatorStrength']>=0 for x in r['states']))
        self.assertAlmostEqual(sum(r['components'].values()),r['energyHa'],places=10)
        self.assertLess(r['trace'][-1]['epcPotentialResidual'],1e-8)
        self.assertLess(r['components']['epcHa'],0)
        self.assertAlmostEqual(r['epGrid']['normalization'],1,places=9)
        with self.assertRaises(ValueError):
            calculate(job(h2,[-2],kind='NEO-DFT'),True)
        with self.assertRaises(ValueError):
            calculate(job(h2,[2],kind='NEO-DFT',method='rhf'),True)

    def test_multisite(self):
        water = [('O',0,0,0),('H',0,.757,.586),('H',0,-.757,.586)]
        for sites,model in [([2,-3],'none'),([2,3],'epc17-1'),([2,3],'epc17-2')]:
            calc = job(water,sites,kind='NEO-TDDFT',roots=4,epc=model)
            out = calculate(calc,True)
            self.assertEqual(len(out['nuclei']),2)
            self.assertAlmostEqual(sum(out['components'].values()),out['energyHa'],places=8)
            self.assertEqual(out['components']['epcHa']==0,model=='none')
            self.assertLess(out['residualHa'],1e-8)
            for state in out['states']:
                self.assertEqual(len(state['nuclearMetrics']),2)
                self.assertAlmostEqual(sum(state['nuclearMetrics']),state['protonMetric'],places=10)
        with self.assertRaises(ValueError):
            calculate(job(water,[2,-3],kind='NEO-DFT',epc='epc17-1'),True)

    def test_composite_cc(self):
        h2 = [('H',0,0,0),('H',0,0,.74)]
        args = job(h2,[2],basis='sto-3g')
        cc = calculate(dict(args,kind='NEO-CCSD(T)'),True)
        m = calculate(dict(args,kind='NEO-MP2'),True)
        self.assertAlmostEqual(m['energyHa'],cc['reference']['energyHa']+cc['mp2']['correlationHa'],places=10)
        self.assertEqual(m['mp2']['terms']['nuclearNuclearHa'],0)
        self.assertAlmostEqual(cc['energyHa'],-1.09745152839,places=8)
        self.assertLess(cc['forbiddenAmplitudeNorm'],1e-10)
        self.assertLess(cc['triplesHa'],0)
        self.assertTrue(0<cc['energyHa']-(-1.09748223528)<4e-5)
        h3 = [('H',0,0,0),('H',0,0,.87),('H',0,.75344,.435)]
        cc2 = calculate(job(h3,[2,-3],kind='NEO-CCSD(T)',charge=1,memoryMB=768),True)
        self.assertLess(cc2['mp2']['terms']['nuclearNuclearHa'],0)
        self.assertAlmostEqual(cc2['energyHa'],-1.23913691532,places=8)
        self.assertLess(cc2['forbiddenAmplitudeNorm'],1e-10)

    def test_cas_orbital_derivative(self):
        rng = np.random.default_rng(42)
        def sym(n):
            m=rng.standard_normal((n,n))
            return .5*(m+m.T)
        n = 5
        l = np.stack([sym(n) for _ in range(5)])
        v = np.einsum('aij,akl->ijkl',l,l)
        mixed = np.einsum('aij,akl->ijkl',l,[sym(3) for _ in range(5)])
        fn,nvar = mc['_cas_problem'](sym(n),v,mixed,sym(3),1,3,2)
        x = rng.standard_normal(nvar)*.1
        derivative = fn(x)[1]
        step = 1e-5
        num = [(fn(x+dx)[0]-fn(x-dx)[0])/(2*step) for dx in np.eye(nvar)*step]
        np.testing.assert_allclose(derivative,num,atol=2e-7,rtol=0)

    def test_casscf(self):
        h2 = [('H',0,0,0),('H',0,0,.74)]
        args = job(h2,[2],kind='NEO-CASSCF')
        full = calculate(args,True)
        self.assertAlmostEqual(full['energyHa'],-1.09748223528,places=8)
        self.assertEqual(full['orbitalRotations'],0)
        truncated = calculate(dict(args,basis='6-31g'),True)
        self.assertTrue(-1.11333257238<truncated['energyHa']<truncated['initialCIHa'])
        self.assertLess(truncated['orbitalGradientNorm'],1e-6)
        self.assertAlmostEqual(sum(truncated['activeNaturalOccupations']),2,places=10)

    def test_limits(self):
        self.assertGreater(mc['_sizes'](7,10,2,3,512)['determinantProducts'],48000)
        self.assertGreater(mc['_sizes'](47,2,1,3,2048)['determinantsPerSpin'],46)
        for args in [(7,10,2,3,32),(30,10,1,3,65536),(10,2,3,1,512),(7,10,1,3,1)]:
            with self.assertRaises(ValueError):
                mc['_sizes'](*args)

    def test_custom_basis_optimization(self):
        h2 = [('H',0,0,0),('H',0,0,.74)]
        args = job(h2,[2],kind='NEO-HF',nuclearBasis={'s':[3,8,18],'p':[6,15]})
        opt = calculate(dict(args,optimizeNuclearBasis=True),True)
        self.assertLess(opt['energyHa'],opt['basisBaselineHa'])
        self.assertEqual(opt['energyHa'],min(row['energyHa'] for row in opt['basisScan']))
        replay = calculate(dict(args,nuclearBasis=opt['optimizedNuclearBasis']),True)
        self.assertAlmostEqual(replay['energyHa'],opt['energyHa'],places=9)
        for bad in ({'s':[1,1]}, {'s':[1,-1]}, {'p':[4]}, {'s':[4],'f':[5]}):
            with self.assertRaises(ValueError):
                calculate(dict(args,nuclearBasis=bad),True)

    def test_mixed_isotope_response(self):
        water = [('O',0,0,0),('H',0,.757,.586),('H',0,-.757,.586)]
        args = job(water,[2,-3],kind='NEO-TDDFT',epc='mass-epc17-2',roots=3)
        direct = calculate(dict(args,responseSolver='direct'),True)
        it = calculate(dict(args,responseSolver='iterative'),True)
        self.assertEqual(it['responseDimension'],54)
        self.assertLess(it['residualHa'],1e-8)
        np.testing.assert_allclose(it['epcMassScales'],[1,.70728229716],atol=1e-10)
        for x,y in zip(direct['states'],it['states']):
            self.assertAlmostEqual(x['excitationEV'],y['excitationEV'],places=7)
            self.assertAlmostEqual(x['oscillatorStrength'],y['oscillatorStrength'],places=8)

    def test_response_large_projection(self):
        rng=np.random.default_rng(983)
        n=420
        diag=np.linspace(.1,5,n)
        z=rng.normal(size=(n,6))*.002
        b=z@z.T
        a=np.diag(diag)+b
        w,_,_=mc['_casida'](a,b,4)
        omega,_,_,err,stats=mc['_paired_davidson'](lambda x:(x@a,x@b),diag,4)
        np.testing.assert_allclose(w,omega,atol=1e-10,rtol=0.)
        self.assertLess(max(err),1e-8)
        self.assertLess(stats['responseMatvecs'],n)

    def test_capped_cc_and_larger_active_space(self):
        h4=[('H',0,0,0),('H',0,0,.74),('H',0,2.,0),('H',0,2.,.74)]
        cc=calculate(job(h4,[2,3,-4],kind='NEO-CCSD(T)',ccVirtuals={'electronic':2,'nuclear':4}),True)
        self.assertEqual(cc['mixedSpinOrbitals'],23)
        self.assertTrue(cc['truncatedVirtuals'])
        self.assertLess(cc['forbiddenAmplitudeNorm'],1e-10)
        self.assertLess(cc['discardedMP2Ha'],0.)
        self.assertAlmostEqual(cc['energyHa'],-2.15319490663,places=8)
        lih=[('Li',0,0,0),('H',0,0,1.6)]
        args=job(lih,[2],kind='NEO-CASSCF',activeElectrons=4,activeOrbitals=6)
        cas=calculate(args,True)
        ci=calculate(job(lih,[2],kind='NEO-FCI',roots=1),True)
        self.assertEqual(cas['ciSolver'],'block-Davidson')
        self.assertEqual(cas['ciDimension'],2415)
        self.assertAlmostEqual(cas['energyHa'],ci['energyHa'],places=8)


if __name__=='__main__':
    unittest.main()
