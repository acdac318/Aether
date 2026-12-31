"""HF torque balance for one length constraint and exactly one fixed atom."""
from pathlib import Path
from unittest.mock import patch
import os,sys,unittest
import numpy as np
from pyscf import lib, gto, scf, __version__

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'pulay' if (here/'pulay/relax.py').exists() else here.parent/'bridge'))
import relax

@patch.dict(os.environ,AETHER_HF_GRADIENT='auto',AETHER_TORQUE_STEP='auto')
@unittest.skipUnless(__version__=='2.15.1','private HF derivatives')
class Torque(unittest.TestCase):
    def plan(self,**updates):
        p=dict(method='HF',multiplicity=2,charge=0,optimizer='lbfgs',coordinate=[0,1],
               gradient=1.e-5,frozen=[0])
        p.update(updates)
        return p

    def test_scale_only_the_residual_block(self):
        class Driver:
            def get_num_vec(self):
                return 2
            def extrapolate(self,nd=None):
                return self._H.copy()

        obj=relax._relative_diis(Driver)()
        gram=np.array([[0.,1.,1.],[1.,4.e-19,-2.e-19],[1.,-2.e-19,8.e-19]])
        obj._H=gram.copy()
        original=obj._H
        result=obj.extrapolate()
        self.assertIs(obj._H,original)
        np.testing.assert_array_equal(obj._H,gram)
        np.testing.assert_array_equal(result[:,0],gram[:,0])
        np.testing.assert_array_equal(result[0],gram[0])
        self.assertGreater(result[1,1],.1)
        np.testing.assert_allclose(result[1:,1:]/result[2,2],gram[1:,1:]/gram[2,2])
        with patch.object(Driver,'extrapolate',side_effect=ValueError):
            with self.assertRaises(ValueError):
                obj.extrapolate(2)
        self.assertIs(obj._H,original)
        np.testing.assert_array_equal(obj._H,gram)

    def test_guards(self):
        m=gto.M(atom='O 0 0 0; O .03 0 1.31; H .73 .3 1.87',spin=1,basis='6-31g',verbose=0)
        self.assertEqual(relax._torque_bond(m,self.plan()),(0,1))
        self.assertEqual(relax._torque_bond(m,self.plan(coordinate=[1,0])),(0,1))
        methyl=gto.M(atom='C 0 0 0; H 1.09 0 0; H -.52 .913 .05; H -.57 -.91 .1',
                     spin=1,basis='6-31g',verbose=0)
        self.assertIsNone(relax._torque_bond(methyl,self.plan()))
        for changes in (dict(multiplicity=1),dict(charge=1),dict(coordinate=[0,1,2]),
                        dict(coordinate=[1,2]),dict(frozen=[]),dict(frozen=[0,2]),
                        dict(optimizer='steepest'),dict(charges=[[0.,0.,0.,1.]]),
                        dict(method='PBE0'),dict(followSurface=True)):
            self.assertIsNone(relax._torque_bond(m,self.plan(**changes)))
        with patch.dict(os.environ,AETHER_TORQUE_STEP='off'):
            self.assertIsNone(relax._torque_bond(m,self.plan()))

    def test_force_rows(self):
        with lib.with_omp_threads(1):
            for symbols, xyz, frozen, tip in (
                ('OOH',[[.3,.5,.1],[1.5,.2,.4],[2.,1.,.6]],0,1),
                ('HCO',[[.917,-.11,-.41],[0.,0.,0.],[.05,.1,1.18]],1,2),
                ('NHH',[[.14,.1,-.18],[-.68,.0,.42],[.95,.18,.38]],0,1)):
                atoms=list(zip(symbols,xyz))
                m=gto.M(atom=atoms,spin=1,basis='6-31g',verbose=0)
                p=self.plan(frozen=[frozen],coordinate=[tip,frozen])
                pair=relax._torque_bond(m,p)
                self.assertEqual(pair,(frozen,tip))
                mf=scf.UHF(m)
                mf.conv_tol=1e-12
                mf.conv_tol_grad=1e-9
                mf.max_cycle=120
                mf.chkfile=None
                mf.DIIS = relax._relative_diis(mf.DIIS)
                mf.kernel()
                self.assertTrue(mf.converged)
                full=mf.nuc_grad_method().kernel()
                full[frozen]=0
                _,u,_=relax.normal(np.array(xyz),p)
                full-=np.sum(full*u)*u
                report={}
                result=relax._torque_tangent(mf,pair,p['gradient'],report)
                self.assertIsNotNone(result)
                self.assertEqual(report['torqueTangent'],tip)
                slices=m.aoslice_by_atom()
                self.assertEqual(report['derivativeRows'],sum(int(b-a) for i,(_,_,a,b) in enumerate(slices) if i not in pair))
                np.testing.assert_allclose(result,full,atol=1.e-8,rtol=0.)
                residual=np.zeros_like(result)
                axis=m.atom_coords()[tip]-m.atom_coords()[frozen]
                other=3-frozen-tip
                residual[other]=np.cross(axis,m.atom_coords()[other]-m.atom_coords()[frozen])
                with patch.object(relax,'_hf_gradient',return_value=residual):
                    self.assertIsNone(relax._torque_tangent(mf,pair,p['gradient'],{}))

if __name__=='__main__':
    unittest.main()
