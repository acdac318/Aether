"""Finite-grid torsional optimization keeps the Cartesian stopping test."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch
import numpy as np
import pyscf
import scipy
from pyscf import lib,gto,dft

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/'bridge/jobs.py'))
verify = runpy.run_path(str(root/'bridge/study_checks.py'))['_molecular_result']
chain = jobs['_torsion_chain']
isolated = jobs['_isolated_rks']
start = [('O',(.12,0.,0.)),('O',(-.05,.03,1.389)),('H',(.04,.946,-.31)),('H',(.891,-.124,1.72))]


class TorsionTests(unittest.TestCase):
    def test_graph_symmetry_and_exclusions(self):
        def eligible(atoms):
            return chain(gto.M(atom=atoms,basis='6-31g',verbose=0))
        self.assertTrue(eligible(start))
        rotated = [(s,(z-.23,x+.41,y-.1)) for s,(x,y,z) in start]
        self.assertTrue(eligible([rotated[i] for i in (2,1,3,0)]))
        self.assertTrue(eligible('H -.94 -.21 .01;O -.06 .06 -.03;N .77 -1.04 .05;O 1.92 -.93 -.20'))
        for atoms in ['N 0 0 0;N 0 0 1.23;H -.93 -.2 -.23;H 1 0 1.51',
                      'O 0 0 0;H .97 0 0;O 5 0 0;H 5.96 0 0',
                      'O 0 0 0;O 0 0 1.45;H 0 0 -.97;H 1.0 0 1.5',
                      'C 0 0 0;O 0 0 1.27;H .95 .02 -.6;H -.94 -.02 -.59',
                      'N 0 0 0;H .94 0 -.36;H -.47 .87 -.33;H -.51 -.8 -.34']:
            self.assertFalse(eligible(atoms))

    def test_branch_guard(self):
        m=gto.M(atom='H 0 0 0;H 0 0 .72',basis='sto-3g',verbose=0)
        f=dft.RKS(m)
        f.mo_energy=np.array([-.5,.2])
        f.mo_occ=np.array([2.,0.])
        f.mo_coeff=np.eye(2)
        self.assertFalse(isolated(f))
        f.converged=True
        self.assertTrue(isolated(f))
        f.mo_occ[:]=1.
        self.assertFalse(isolated(f))
        f.mo_occ[:]=[2.,0.]
        f.mo_energy[:]=[.012,.0121]
        self.assertFalse(isolated(f))

    @unittest.skipUnless(sys.platform=='win32' and pyscf.__version__=='2.15.1'
                         and np.lib.NumpyVersion(scipy.__version__)>='1.12.0','qualified RKS worker')
    def test_torsion_scf_trajectory(self):
        q=dict(method='b3lyp',task='opt',basis='6-31g',charge=0,multiplicity=1,
               atoms=[dict(el=s,x=x,y=y,z=z) for s,(x,y,z) in start],
               cores=1,memoryMB=768,pyscf=dict(optSteps=45,maxCycle=100,convTol=1.e-11,
                                               optGradientTol=1.e-5,grid=2))
        with lib.with_omp_threads(1),patch.dict(os.environ,AETHER_OPT_METRIC='auto',AETHER_INTERNAL_OPT='on'):
            result=jobs['run'](q,verbose=0)
        self.assertEqual(verify(q,result),'')
        opt=result['execution']['optimization']
        self.assertEqual(opt['coordinates'],'redundant-internal')
        self.assertEqual(opt['evaluations'],result['execution']['scfCalls'])
        self.assertEqual(opt['accepted']+1+opt['rejected'],opt['evaluations'])
        self.assertLessEqual(result['maxGradientHaBohr'],q['pyscf']['optGradientTol'])
        self.assertEqual(result['spinSquare'],0.)
        self.assertAlmostEqual(result['energy'],-151.49108920033902,delta=1.e-9)
