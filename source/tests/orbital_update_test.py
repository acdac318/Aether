"""Displaced SCF response, including protection of soft spin rotations."""
import os, runpy, unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from pyscf import scf, gto, lib

api=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/aether_scf.py'))


class OrbitalResponse(unittest.TestCase):
    def pair(self,atom,spin,accepted):
        m=gto.M(atom=atom,basis='6-31g',spin=spin,verbose=0,max_memory=1024)
        def fresh(mol):
            f=scf.UHF(mol) if spin else scf.RHF(mol)
            f.chkfile=None
            f.conv_tol=1.e-12
            f.conv_tol_grad=1.e-9
            f.max_cycle=120
            return f
        with lib.with_omp_threads(1):
            f,_,report=api['solve'](fresh(m),target='reference')
            self.assertTrue(f.converged)
            dm=f.make_rdm1()
            frozen=dm.copy()
            xyz=m.atom_coords()
            xyz[-1,2]+=.002
            moved=m.set_geom_(xyz,unit='Bohr',inplace=False)
            runs=[]
            for mode in ('off','on'):
                with patch.dict(os.environ,AETHER_HF_RESPONSE=mode):
                    q,_,r=api['solve'](fresh(moved),dm,target='reference')
                self.assertTrue(r['converged'] and r['trace'][-1]['verification'])
                self.assertTrue(api['verify_rebuild'](q,{},1.e-12,1.e-9))
                self.assertEqual(any(x.get('orbitalNewton') for x in r['trace']),accepted and mode=='on')
                if accepted and mode=='on':
                    self.assertTrue(r['orbitalResponse']['verified'])
                np.testing.assert_array_equal(frozen,dm)
                runs.append(q)
            self.assertLess(abs(runs[0].e_tot-runs[1].e_tot),1.e-11)
            np.testing.assert_allclose(runs[0].make_rdm1(),runs[1].make_rdm1(),rtol=0,atol=1.e-8)
    def test_lih(self):
        self.pair('Li 0 0 0; H 0 0 1.6',0,True)
    def test_amidogen(self):
        self.pair('N 0 0 0; H 0 .802 .618; H 0 -.802 .618',1,True)
    def test_hydroxyl(self):
        self.pair('O 0 0 0; H 0 0 .97',1,False)

if __name__=='__main__':
    unittest.main()
