"""Small full-frequency cross-checks of the HF and grid-response shortcuts."""
from contextlib import ExitStack
from pathlib import Path
import os, runpy, unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, scf, lib
from pyscf.hessian.uhf import Hessian

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"jobs.py"))
water = [('O',0.,0.,0.), ('H',0.,.757,.586), ('H',0.,-.757,.586)]


def job(geom,method='pbe0',basis='sto-3g',**overrides):
    return dict(method=method,task='freq',charge=0,multiplicity=2 if method=='uhf' else 1,
                cores=1,memoryMB=1024,basis=basis,atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in geom],
                pyscf=dict(dict(numericalHessian=method!='uhf',convTol=1.e-11,grid=0),**overrides))


class HessianChecks(unittest.TestCase):
    def setUp(self):
        stack=ExitStack()
        self.addCleanup(stack.close)
        stack.enter_context(lib.with_omp_threads(1))
        stack.enter_context(patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE='on',AETHER_DISPLACEMENT_SYMMETRY='on'))

    def compare(self,spec):
        run=jobs['run']
        with patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE='off',AETHER_DISPLACEMENT_SYMMETRY='off'):
            reference=run(spec,verbose=0)
        current=run(spec,verbose=0)
        for key in ('orbitals','energy','dipole','spinSquare','charges','converged','atoms'):
            self.assertEqual(current[key],reference[key])
        np.testing.assert_allclose(current['frequencies'],reference['frequencies'],rtol=0,atol=1.e-7)
        return reference['execution']['scfCalls'],current['execution']['scfCalls']

    def test_uhf_radical(self):
        original=Hessian.partial_hess_elec
        centres=[]
        def recorded(h,*args,**kw):
            centres.append(list(args[3]))
            return original(h,*args,**kw)
        spec=job([('O',0.,0.,0.),('H',0.,0.,.97)],'uhf','6-31g')
        with patch.object(Hessian,'partial_hess_elec',recorded):
            # Verify the legacy single-centre fallback and the mixed-block
            # path against the same independent all-centre Hessian.
            with patch.dict(os.environ,AETHER_PAIR_HESSIAN="off"):
                self.assertEqual(self.compare(spec),(1,1))
            self.assertEqual(centres,[[0,1],[1]])
            centres.clear()
            with patch.dict(os.environ,AETHER_PAIR_HESSIAN="on"):
                self.assertEqual(self.compare(spec),(1,1))
            from pyscf import __version__
            self.assertEqual(centres,[[0,1]] if __version__=="2.15.1" else [[0,1],[1]])

    def test_moving_dft_grid(self):
        self.assertEqual(self.compare(job([('F',0.,0.,0.),('H',0.,0.,.917)],masses=[0,2.01410177812])),(13,5))

    def test_water_site_exchange_and_odd_basis(self):
        self.assertEqual(self.compare(job(water,'rhf','6-31g*',masses=[0,2.01410177812,0])),(19,10))

    def test_conservative_selection(self):
        mol=gto.M(atom=water,basis='sto-3g',verbose=0)
        f=scf.RHF(mol).run(conv_tol=1.e-11)
        dm=f.make_rdm1()
        xyz=mol.atom_coords()
        def sym(x=xyz,density=dm,**options):
            return jobs['_displacement_symmetry'](f,dict(jobs['DEFAULTS'],**options),x,density)
        self.assertEqual(set(sym()[1]),{0,1})
        self.assertEqual(set(sym(basisMap={'2':'sto-3g'})[1]),{0})
        x=xyz.copy()
        x[1,0]=1.e-14
        self.assertFalse(sym(x)[1])
        broken=dm.copy()
        broken[0,2]=broken[2,0]=.004
        self.assertNotIn(0,sym(density=broken)[1])
        for opt in (dict(aetherSCF="auto"),dict(ri=True),dict(device="gpu"),dict(solvent="ddcosmo")):
            self.assertFalse(sym(**opt)[1])
        f.mo_energy[:]=0.
        self.assertFalse(sym()[1])


if __name__=='__main__':
    unittest.main()
