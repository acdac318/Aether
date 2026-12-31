"""A displaced RKS calculation uses the Hessian response only as a predictor."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
import pyscf
from pyscf import dft, gto, lib

root=Path(__file__).resolve().parents[1]
theory=runpy.run_path(str(root/'bridge/theory.py'))
jobs=theory['_engine']('jobs.py')


@unittest.skipUnless(pyscf.__version__=='2.15.1','versioned PySCF adapter')
class InfraredResponse(unittest.TestCase):
    def test_displaced_dipole_and_two_sided_retry(self):
        spec=dict(kind='IR',method='b3lyp',cores=1,basis='6-31g',
                  atoms=[dict(el='H',x=.1,y=0.,z=.021),dict(el='F',x=0.,y=0.,z=.954)])
        compute=theory['calculate']
        with patch.dict(os.environ,AETHER_IR_PREDICT='off'):
            original=compute(spec)
        self.assertNotIn('dipoleSCF',original)
        with patch.dict(os.environ,AETHER_IR_PREDICT='on'):
            fast=compute(spec)
            # One apparently valid direction followed by an unsafe solve.
            # Neither sign may use the fast result for this pair.
            fake=dict(dipole=np.ones(3)*100,cycles=2,residual=1.e-13)
            with patch.dict(compute.__globals__,_ir_correct=lambda *args,it=iter((fake,None)):next(it)):
                retry=compute(spec)
        self.assertEqual(retry['dipoleSCF']['fallbackPairs'],1)
        self.assertEqual(retry['modes'],original['modes'])
        self.assertEqual(fast['dipoleSCF']['solvedPairs'],1)
        self.assertLess(fast['dipoleSCF']['maxResidualHa'],1.e-11)
        self.assertEqual(fast['dipoleDerivative'],'central-normal')
        self.assertEqual(original['modes'][0]['frequency'],fast['modes'][0]['frequency'])
        self.assertEqual(original['energyHa'],fast['energyHa'])
        # Independent fresh SCFs at both displaced coordinates.
        mol=gto.M(atom='H .1 0 .021; F 0 0 .954',basis='6-31g',verbose=0)
        mode=fast['modes'][0]
        delta=np.array(mode['displacements']).reshape(2,3)*fast['dipoleStep']/np.sqrt(mode['reducedMass'])
        mu=[]
        for sign in (1.,-1.):
            moved=mol.set_geom_(mol.atom_coords()+sign*delta,unit='Bohr',inplace=False)
            mf=dft.RKS(moved,xc='b3lyp')
            mf.chkfile=None
            mf.conv_tol=1.e-13
            mf.conv_tol_grad=1.e-9
            mf.max_cycle=100
            mf.kernel()
            self.assertTrue(mf.converged)
            mu.append(mf.dip_moment(unit='AU',verbose=0))
        derivative=(mu[0]-mu[1])/(2*fast['dipoleStep'])
        self.assertLess(abs(mode['intensity']-fast['intensityFactor']*(derivative@derivative)),1.e-4)

    def test_no_response_for_density_pruning(self):
        with lib.with_omp_threads(1):
            mol=gto.M(atom='H 0 0 0;H 0 0 .74',basis='sto-3g',verbose=0)
            mf=dft.RKS(mol,xc='pbe0')
            mf.small_rho_cutoff=1.e-8
            mf.converged=True
            solver=mf.Hessian()
            record={}
            with patch.object(solver,'kernel',return_value=3):
                self.assertEqual(jobs['_ir_rks_orbitals'](mf,solver,record),3)
            self.assertEqual(record,{})
            self.assertNotIn('solve_mo1',vars(solver))
