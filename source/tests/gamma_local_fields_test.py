"""Compare the compact Gamma fields to full reciprocal sums on a skew cell."""
from pathlib import Path
import runpy
import unittest

import numpy as np
from pyscf.pbc import gto
from pyscf.pbc.gto import pseudo


fields=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/gamma_fields.py'))['fields']


class LocalFields(unittest.TestCase):
    def test_singleton_and_repeated_elements(self):
        cell=gto.Cell()
        cell.a=[[5.,.03,.1],[.13,4.81,.07],[.31,.28,5.17]]
        cell.atom='Li .3 .5 .2; H 1.7 .2 1.; H 1.4 2.5 .1; H 3.2 3.4 3.1'
        cell.pseudo='gth-pade'
        cell.basis='gth-szv'
        cell.verbose=0
        cell.build()
        grid=(45,47,25)  # cross the 2,048-row boundary
        s2=np.array([.02,.07,.11,.13,.25])
        f,_,local=fields(cell,grid,[1,2],s2,True,lambda:None,None,None,1)
        gv=cell.get_Gv(grid)
        phase=np.exp(-1j*(cell.atom_coords()@gv.T))
        vg=(-pseudo.get_vlocG(cell,gv)*phase).sum(axis=0)
        direct=np.fft.ifftn(vg.reshape(grid)).real.ravel()
        np.testing.assert_allclose(local,direct,atol=1.e-12,rtol=1.e-12)
        self.assertGreater(len(f.g2),1024)
        g=np.zeros((len(f.g2),3))
        g[:,0]=np.sqrt(f.g2)
        ions=-pseudo.get_vlocG(cell,g)[1]
        reference=np.expm1(f.g2[:,None]*(-.5*s2))*ions[:,None]
        np.testing.assert_array_equal(f.table,reference)


if __name__=='__main__':
    unittest.main()
