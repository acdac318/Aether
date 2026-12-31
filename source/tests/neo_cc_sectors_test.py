"""Exact particle-number sectors, GCCSD storage and tensor equivalence."""
from pathlib import Path
import os
import runpy
import unittest
from itertools import combinations
from types import SimpleNamespace
from unittest.mock import patch

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
os.environ['PYSCF_CONFIG_FILE']=os.devnull

import numpy as np
from pyscf import gto, lib, __version__
from pyscf.cc import gccsd, gccsd_t

lib.num_threads(1)
bridge=Path(__file__).resolve().parents[1]/'bridge'
mc=runpy.run_path(str(bridge/'multicomponent.py'))
solve=runpy.run_path(str(bridge/'theory.py'))['calculate']


class CoupledSectors(unittest.TestCase):
    def test_counts(self):
        for occ,vir in [([1,1,1],[1,1,22]),([1,1,1,1],[1,1,22,22]),
                        ([2,2,1],[4,4,7]),([5,5,1,1],[3,3,6,6]),([1,1,1],[1,1,1])]:
            labels=np.repeat(np.arange(len(occ)),vir)
            expected=[(a,b,c) for c,b,a in combinations(range(len(labels)),3)
                      if all(np.bincount(labels[[a,b,c]],minlength=len(occ))<=occ)]
            actual=list(zip(*mc['_allowed_triples'](labels,occ)))
            self.assertEqual(actual,sorted(expected))
            if vir==[1,1,22]:
                self.assertEqual(len(actual),22)

    def test_vector_order_and_signs(self):
        rng=np.random.default_rng(141)
        for no,nv in [(3,6),(4,46),(5,30),(12,15)]:
            t1=rng.normal(size=(no,nv))
            t2=rng.normal(size=(no,no,nv,nv))
            pack,unpack=mc['_cc_vectors'](no,nv)
            ref=gccsd.amplitudes_to_vector(t1,t2)
            buf=np.empty_like(ref)
            vec=pack(t1,t2,out=buf)
            self.assertTrue(np.shares_memory(vec,buf))
            np.testing.assert_array_equal(ref,vec)
            u=gccsd.vector_to_amplitudes(ref,no+nv,no)
            v=unpack(vec)
            for a,b in zip(u,v):
                np.testing.assert_array_equal(a,b)
            np.testing.assert_array_equal(pack(*v),vec)

    def test_factorization_dense_and_sparse(self):
        rng=np.random.default_rng(411)
        for no,nv in [(3,9),(4,22),(5,11),(11,12)]:
            e=gccsd._PhysicistsERIs(gto.Mole())
            e.nocc=no
            e.mo_energy=np.arange(no+nv,dtype=float)
            e.fock=np.diag(e.mo_energy)
            rand=lambda *s:rng.normal(0,.1,size=s)
            for key in 'oooo ooov oovv ovov ovvo ovvv vvvv'.split():
                setattr(e,key,rand(*[no if x=='o' else nv for x in key]))
            for sparse in (False,True):
                if sparse:e.vvvv[abs(e.vvvv)<=.17]=0.
                update=mc['_cc_action'](e)
                t=rand(no,nv),rand(no,no,nv,nv)
                base=gccsd.update_amps(SimpleNamespace(level_shift=0.),*t,e)
                for a,b in zip(base,update(*t,e)):
                    np.testing.assert_allclose(a,b,atol=1.e-13,rtol=0)

    @unittest.skipUnless(__version__=='2.15.1','optimized GCCSD hooks target PySCF 2.15.1')
    def test_real_isotope_pair(self):
        for iso in ('H','D'):
            req=dict(kind='NEO-CCSD(T)',basis='sto-3g',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0,.74)],
                     nuclei=[dict(atom=2,isotope=iso)])
            with patch.dict(os.environ,AETHER_NEO_CC='0'):
                baseline=solve(req.copy(),advanced=True)
            with patch.dict(os.environ,AETHER_NEO_CC='1'),patch.object(gccsd_t,'kernel',side_effect=AssertionError('unexpected fallback')):
                new=solve(req.copy(),advanced=True)
            for key in ['energyHa','correlationHa','triplesHa','singlesNorm','doublesNorm']:
                self.assertAlmostEqual(new[key],baseline[key],delta=1.e-13)
            self.assertEqual(new['forbiddenAmplitudeNorm'],0.)
            self.assertEqual(new['reference'],baseline['reference'])

    def test_triples_against_unfiltered_solver(self):
        rng=np.random.default_rng(241)
        for occ,vir in [([3,3,1],[4,4,5]),([2,2,1,1],[3,3,4,4])]:
            no,nv=sum(occ),sum(vir)
            labels=np.r_[np.repeat(np.arange(len(occ)),occ),np.repeat(np.arange(len(vir)),vir)]
            n=no+nv
            same=labels[:,None]==labels
            c=rng.normal(0.,.05,(n,n,n,n))
            c*=same[:,:,None,None]&same[None,None,:,:]
            c+=c.swapaxes(0,1).copy()
            c+=c.swapaxes(2,3).copy()
            c+=c.transpose(2,3,0,1).copy()
            g=c.transpose(0,2,1,3)-c.transpose(0,2,3,1)
            e=gccsd._PhysicistsERIs(gto.Mole())
            e.nocc=no
            e.mo_energy=np.arange(n,dtype=float)-no
            e.fock=np.diag(e.mo_energy)
            e.ooov=g[:no,:no,:no,no:]
            e.oovv=g[:no,:no,no:,no:]
            e.ovvv=g[:no,no:,no:,no:]
            t1=rng.normal(0.,.02,(no,nv))*same[:no,no:]
            t2=e.oovv/(1.+np.arange(nv)[None,:]+np.arange(nv)[:,None])
            ref=gccsd_t.kernel(None,e,t1,t2)
            new=mc['_neo_triples'](e,t1,t2,labels[no:],occ)
            self.assertAlmostEqual(ref,new,delta=1.e-13)

    @unittest.skipUnless(__version__=='2.15.1','optimized GCCSD hooks target PySCF 2.15.1')
    def test_bad_factorization_restarts(self):
        s=dict(kind='NEO-CCSD',basis='sto-3g',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0,.74)],
               nuclei=[dict(atom=2,isotope='H')])
        api=solve.__globals__['_engine']('multicomponent.py')
        calls=[]
        def wrong(t1,t2,eris):
            calls.append(1)
            return np.zeros_like(t1),np.zeros_like(t2)
        with patch.dict(os.environ,AETHER_NEO_CC='0'):
            baseline=solve(s.copy(),advanced=True)
        with patch.dict(os.environ,AETHER_NEO_CC='1'),patch.dict(
                api['_coupled_cluster'].__globals__,_cc_action=lambda eris:wrong):
            new=solve(s.copy(),advanced=True)
        self.assertTrue(calls)
        self.assertEqual(new,baseline)

    @unittest.skipUnless(__version__=='2.15.1','product sector tested with PySCF 2.15.1')
    def test_product_derivative_against_tight_full_equations(self):
        for isotope,kind in [('D','NEO-CCSD(T)'),('H','NEO-CCSD')]:
            req=dict(kind=kind,basis='sto-3g',gradient=True,cores=1,
                     atoms=[dict(el='H',x=0,y=0,z=z) for z in (0.,.85)],
                     nuclei=[dict(atom=2,isotope=isotope)])
            with patch.dict(os.environ,AETHER_NEO_CC='0'):
                ref=solve(req.copy(),advanced=True)
            with patch.dict(os.environ,AETHER_NEO_CC='1'):
                result=solve(req.copy(),advanced=True)
            self.assertTrue(result['ccDerivative']['threeParticle'])
            self.assertFalse(ref['ccDerivative']['threeParticle'])
            self.assertLess(result['ccDerivative']['residualNorm'],1.e-10)
            self.assertLess(result['ccDerivative']['energyChangeHa'],1.e-12)
            self.assertEqual(result['forbiddenAmplitudeNorm'],0.)
            self.assertEqual(result['reference'],ref['reference'])
            for key in ('energyHa','ccsdCorrelationHa','triplesHa'):
                self.assertAlmostEqual(result[key],ref[key],delta=1.e-11)
            np.testing.assert_allclose(result['gradientHaBohr'],ref['gradientHaBohr'],
                                       rtol=0,atol=1.e-8)

    def test_reject_unconverged(self):
        with self.assertRaises(ValueError):
            solve(dict(kind='NEO-CCSD(T)',basis='sto-3g',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0,.74)],
                       nuclei=[dict(atom=2,isotope='H')],maxCycle=2),advanced=True)


if __name__=='__main__':
    unittest.main()
