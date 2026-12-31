"""Compact HF local one-electron work. No sharing across geometries or starts."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch, Mock
from collections import Counter

import numpy as np
from pyscf import lib, gto, scf

api=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'aether_scf.py'))


class LocalCore(unittest.TestCase):
    def setUp(self):
        self.addCleanup(lib.num_threads,lib.num_threads())
        lib.num_threads(1)

    def reference(self,r):
        m=gto.M(atom=[('N',(0,0,0)),('H',(0,.802,.618)),('H',(0,-.802,r))],
                spin=1,basis='6-31g',verbose=0,max_memory=768)
        f=scf.UHF(m)
        f.chkfile=None
        f.conv_tol=1.e-12
        f.conv_tol_grad=1.e-9
        f.max_cycle=120
        return f

    def chain(self):
        mem=api['PathMemory']()
        mem.geometry_response=True
        a,_,rep=api['solve'](self.reference(.618),target='response',memory=mem)
        self.assertTrue(a.converged and not rep['warnings'])
        return mem,a.make_rdm1()

    def test_local_operator_and_metric(self):
        with patch.dict(os.environ,AETHER_HF_RESPONSE='on'):
            mem,dm=self.chain()
            for r in (.619,.620):
                f=self.reference(r)
                orig=gto.Mole.intor
                count=Counter()
                def record(s,name,*args,**kwargs):
                    if s is f.mol:
                        count[name]+=1
                    return orig(s,name,*args,**kwargs)
                with patch.object(gto.Mole,'intor',record):
                    f,_,rep=api['solve'](f,dm,target='response',memory=mem)
                self.assertTrue(f.converged and not rep['warnings'])
                self.assertTrue(rep['orbitalResponse']['verified'])
                self.assertTrue(rep['orbitalResponse']['reusedLocalCore'])
                for operator in ('int1e_kin','int1e_nuc','int1e_ovlp'):
                    self.assertEqual(count[operator],1)
                self.assertTrue(api['verify_rebuild'](f,{},1e-12,1e-9))
                dm=f.make_rdm1()

    def test_independent_fock_check(self):
        with patch.dict(os.environ,AETHER_HF_RESPONSE='on'):
            mem,dm=self.chain()
            verify=api['verify_rebuild']
            def probe(f,report,tol,grad,**kwargs):
                np.testing.assert_array_equal(kwargs['_local_core'],f.get_hcore())
                backend=f.get_veff
                with patch.object(f,'get_veff',side_effect=lambda *a,**k: backend(*a,**k)+.01*np.eye(f.mol.nao)):
                    return verify(f,report,tol,grad,**kwargs)
            with patch.dict(api['solve'].__globals__,verify_rebuild=probe):
                f,_,rep=api['solve'](self.reference(.619),dm,target='response',memory=mem)
            self.assertFalse(f.converged)
            self.assertIn('rebuild-failed',rep['warnings'])
            self.assertFalse(rep['orbitalResponse']['verified'])

    def test_custom_core_uses_driver(self):
        with patch.dict(os.environ,AETHER_HF_RESPONSE='on'):
            mem,dm=self.chain()
            f=self.reference(.619)
            f.get_hcore=Mock(wraps=f.get_hcore)
            f,_,rep=api['solve'](f,dm,target='response',memory=mem)
            self.assertTrue(f.converged and f.get_hcore.called)
            self.assertFalse(rep['compactHFLoop'])
            self.assertNotIn('orbitalResponse',rep)


if __name__ == '__main__':
    unittest.main()
