"""Explicit state-following never labels a non-Aufbau UKS state as ground."""
import os, runpy, unittest
from unittest.mock import patch
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
from pyscf import dft, gto
import numpy as np

module=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'aether_scf.py'))
tracked=module['solve_tracked_pair']

def oh():
    m=gto.M(atom='O 0 0 0; H 0 0 .97',spin=1,basis='6-31g',verbose=0,max_memory=1024)
    f=dft.UKS(m,xc='lda,vwn')
    f.chkfile=None
    f.grids.level=2
    f.max_cycle=100
    f.conv_tol=1.e-11
    return f


class UKSPair(unittest.TestCase):
    def test_oh(self):
        f=oh()
        _,_,r=tracked(f)
        self.assertTrue(f.converged and r['converged'])
        self.assertLess(r['cycles'],f.max_cycle)
        self.assertTrue(r['trace'][-1]['verification'])
        self.assertTrue(r['orbitalTracking']['rebuild']['verified'])
        self.assertGreater(r['orbitalTracking']['tracked'],0)
        self.assertAlmostEqual(r['energyHa'],-75.13515818027115,delta=1e-8)
        self.assertEqual(r['state'],'review')
        self.assertIn('non-aufbau',r['warnings'])
        self.assertIn('state-following',r['warnings'])
        self.assertNotIn('get_occ',vars(f))
        np.testing.assert_array_equal(f.mo_occ.sum(axis=1),f.nelec)
        self.assertLess(abs(r['spinSquare']-.75),.01)

    def test_no_orientation_for_split_or_triple(self):
        f=oh()
        coeff=np.stack([np.eye(f.mol.nao)]*2)
        energy=np.stack([np.arange(f.mol.nao,dtype=float)]*2)
        energy[1,2:5]=2.
        with module['_track_initial_pair'](f) as log:
            f.get_occ(energy,coeff)
            self.assertFalse(log['pairs'])
        self.assertNotIn('get_occ',vars(f))

    def test_reset_and_refuse_overrides(self):
        f=oh()
        with patch.dict(tracked.__globals__,solve=unittest.mock.Mock(side_effect=RuntimeError('stop'))):
            with self.assertRaisesRegex(RuntimeError,'stop'):
                tracked(f)
        self.assertNotIn('get_occ',vars(f))
        f.get_occ=lambda *args:None
        with self.assertRaises(ValueError):
            tracked(f)
        self.assertIn('get_occ',vars(f))

if __name__=='__main__':unittest.main()
