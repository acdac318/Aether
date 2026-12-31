"""Numerical equivalence and fallback boundaries for in-memory NEO transforms."""
import os
from decimal import Decimal,localcontext
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'

import numpy as np
from pyscf import ao2mo, gto, scf

bridge=Path(__file__).resolve().parents[1]/'bridge'
neo=runpy.run_path(str(bridge/'multicomponent.py'))
source=neo['_eri_source']


class PackedTransform(unittest.TestCase):
    def setUp(self):
        self.mol=gto.M(atom='Li 0 0 0; H 0 0 1.6',basis='6-31g',verbose=0)
        self.mf=scf.RHF(self.mol)
        self.mf.chkfile=None
        self.mf.conv_tol=1.e-11
        self.mf.kernel()
        self.assertTrue(self.mf.converged)

    def test_direct_tensor(self):
        m=self.mol
        mf=self.mf
        c=mf.mo_coeff
        o,v=c[:,:2],c[:,2:]
        raw=m.intor('int2e',aosym='s1')
        eri=source(m,mf)
        self.assertIs(eri,mf._eri)
        previous=eri.copy()
        for coeffs in ((o,v,o,v), (c,)*4, (c[:,1:4],)*4):
            direct=np.einsum('pqrs,pi,qj,rk,sl->ijkl',raw,*coeffs,optimize=True)
            fast=ao2mo.general(eri,coeffs,compact=False).reshape(direct.shape)
            legacy=ao2mo.general(m,coeffs,compact=False).reshape(direct.shape)
            np.testing.assert_allclose(fast,direct,atol=2.e-13,rtol=0)
            np.testing.assert_allclose(fast,legacy,atol=2.e-13,rtol=0)
        np.testing.assert_array_equal(previous,eri)

    def test_geometry_and_fallbacks(self):
        m=self.mol
        mf=self.mf
        other=m.set_geom_('Li 0 0 0; H 0 0 1.605',inplace=False)
        self.assertIs(source(other,mf),other)
        for option,value in [('converged',False),('max_memory',0),('get_jk',lambda:None),
                             ('_eri',None),('_eri',mf._eri.astype(np.float32)),
                             ('_eri',mf._eri[:-1])]:
            with self.subTest(option=option), patch.object(mf,option,value):
                self.assertIs(source(m,mf),m)
        with m.with_range_coulomb(.3):
            self.assertIs(source(m,mf),m)

    def test_neutral_and_ionic_guesses(self):
        geo=runpy.run_path(str(bridge/'neo_geometry.py'))
        for el,charge in [('Li',0),('He',1)]:
            m=gto.M(atom=f'{el} 0 0 0; H .04 .08 1.3',basis='sto-3g',charge=charge,verbose=0)
            ref=scf.RHF(m)
            ref.chkfile=None
            ref.conv_tol=1.e-11
            ref.kernel()
            trial=geo['_reference'](m,{'kind':'NEO-MP2'})
            self.assertTrue(ref.converged and trial.converged)
            self.assertAlmostEqual(ref.e_tot,trial.e_tot,delta=1.e-12)
            np.testing.assert_array_equal(ref.mo_occ,trial.mo_occ)
            np.testing.assert_allclose(ref.make_rdm1(),trial.make_rdm1(),atol=1.e-11,rtol=0)


class DerivativePrecision(unittest.TestCase):
    def test_small_correlation_shift(self):
        geo=runpy.run_path(str(bridge/'neo_geometry.py'))
        # Sub-ulp in the total, representable within the correlation term.
        plus=(-100.,-.055000000000001)
        minus=(-100.,-.055)
        with localcontext() as ctx:
            ctx.prec=80
            target=float((sum(map(Decimal,plus))-sum(map(Decimal,minus)))/Decimal(2*geo['STEP']))
        self.assertEqual(sum(plus),sum(minus))
        self.assertEqual(geo['_central_difference'](plus,minus),target)
        self.assertEqual(geo['_central_difference']((plus[1],),(minus[1],)),target)


if __name__=='__main__':
    unittest.main()
