"""Gamma Gaussian image folding, reciprocal derivatives and whole H/D solves."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib
from pyscf.pbc import gto

ROOT=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(ROOT/'bridge/periodic_neo.py'))
bloch=neo['bloch']


class GammaOrbitals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cell=gto.Cell(a=[[3.25,0,0],[.15,3.34,0],[-.02,.11,3.33]],
            atom='O 1.27 1.34 1.16; H 1.93 1.31 1.84; H .45 1.35 1.64',
            basis='gth-szv',pseudo='gth-pade',precision=1.e-4,verbose=0).build()
        cls.k=np.zeros((1,3))
        # Deliberately coarse FFT to stress folding. No SCF on this grid.
        cls.grid=(13,15,17)
        cls.info=bloch['reciprocal_grid'](cls.cell,cls.k,cls.grid,1536)

    def test_aliases_p_shell_and_all_center_derivatives(self):
        _,index,_,ng=self.info
        self.assertGreater(len(index),ng)
        with lib.with_omp_threads(1):
            plan=neo['_gamma_real_plan'](self.cell,self.grid,self.info)
            for deriv in (False,True):
                args=(self.cell,self.k,self.grid,self.info)
                expected=np.asarray(next(bloch['evaluate'](*args,derivatives=deriv)))
                got=np.asarray(next(plan['evaluate'](*args,derivatives=deriv)))
                self.assertEqual(got.dtype,np.float64)
                np.testing.assert_allclose(got,expected,atol=2e-13,rtol=0.)
            with self.assertRaisesRegex(ValueError,'Inconsistent Gamma'):
                next(plan['evaluate'](self.cell,self.k+.03,self.grid,self.info))

    def test_unpaired_fourier_samples_fall_back(self):
        gv,index,r2,ng=self.info
        plan=neo['_gamma_real_plan']
        self.assertIsNone(plan(self.cell,self.grid,(gv[1:],index[1:],r2,ng)))
        self.assertIsNone(plan(self.cell,self.grid,(gv,index[:-1],r2,ng)))
        for i in (0,len(index)//2,len(index)-1):
            broken=index.copy()
            broken[i]+=ng
            self.assertIsNone(plan(self.cell,self.grid,(gv,broken,r2,ng)))
        for stride in (1,self.grid[2],self.grid[1]*self.grid[2]):
            broken=index.copy()
            broken[1]=(broken[1]+stride)%ng
            self.assertIsNone(plan(self.cell,self.grid,(gv,broken,r2,ng)))

    def test_inversion_grid_matches_full_box_with_nonzero_k_and_aliases(self):
        # The bounding sphere is symmetric even if the subsequent G+k
        # selection is not. Compare every retained image, in order.
        cell=self.cell
        for kpts,grid in ((self.k,self.grid),
                          (np.array([[.11,-.03,.09],[-.02,.07,-.18]]),(12,17,16))):
            gv,index,r2,ng=bloch['reciprocal_grid'](cell,kpts,grid,1536)
            limit=np.sqrt(r2)+np.max(np.linalg.norm(kpts,axis=1))+1e-10
            bounds=np.ceil(limit*np.linalg.norm(cell.lattice_vectors(),axis=1)/(2*np.pi)).astype(int)
            self.assertGreater(np.prod(2*bounds+1),4096)
            axes=[np.arange(-n,n+1) for n in bounds]
            m=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
            full=m@cell.reciprocal_vectors()
            keep=np.einsum('ij,ij->i',full,full)<=limit*limit
            self.assertEqual(ng,np.prod(grid))
            np.testing.assert_array_equal(gv,full[keep])
            np.testing.assert_array_equal(index,np.ravel_multi_index(tuple(m[keep].T),grid,mode='wrap'))
            for k in kpts:
                shift=gv+k
                expected=full[keep]+k
                np.testing.assert_array_equal(np.einsum('ij,ij->i',shift,shift)<=r2,
                                              np.einsum('ij,ij->i',expected,expected)<=r2)

    def test_anisotropic_image_boxes_and_mesh_edges(self):
        # The sizing sphere uses a safety margin. Include a reciprocal
        # vector on the actual cutoff and many wraps on all three axes.
        from unittest.mock import patch
        cell=self.cell.copy()
        kpts=np.zeros((1,3))
        for stretch in ((5.,9.,14.),(14.,5.,9.),(9.,14.,5.)):
            # Radius 4 and integer lattice bounds (plus the safety margin).
            lattice=np.diag(stretch)*(2*np.pi/4.)
            basis=4.**2/(4*48)
            with patch.object(cell,'lattice_vectors',return_value=lattice), \
                 patch.object(cell,'bas_exp',return_value=np.array([basis])):
                grid=(3,4,5)
                gv,idx,r2,ng=bloch['reciprocal_grid'](cell,kpts,grid,256)
                lim=np.sqrt(r2)+1.e-10
                bounds=np.ceil(lim*np.linalg.norm(lattice,axis=1)/(2*np.pi)).astype(int)
                self.assertGreater(np.prod(2*bounds+1),4096)
                points=np.indices(2*bounds+1).reshape(3,-1).T-bounds
                expected=points@cell.reciprocal_vectors()
                keep=np.einsum('ij,ij->i',expected,expected)<=lim*lim
                np.testing.assert_array_equal(gv,expected[keep])
                np.testing.assert_array_equal(idx,np.ravel_multi_index(tuple(points[keep].T),grid,mode='wrap'))
                self.assertEqual(ng,60)
                self.assertIsNone(bloch['reciprocal_grid'](cell,kpts,grid,0))

    def test_gamma_gradient_against_full_transform(self):
        q=json.loads((ROOT/'examples/periodic-rocksalt.json').read_text())
        q.update(gradient=True,symmetry='time-reversal',toleranceHa=1e-9,cores=1,memoryMB=1536)
        q['bands'].update(mesh=[1,1,1],precision=1e-5)
        q['bands']['atoms'][1].update(x=2.095,y=.02,z=-.01)
        with patch.dict(os.environ,AETHER_GAMMA_RFFT='off'):
            a=neo['calculate'](copy.deepcopy(q))
        # Isolate the real transform. Check paired seed reuse separately.
        with patch.dict(os.environ,AETHER_GAMMA_RFFT='auto',AETHER_REAL_GRADIENT='auto',
                        AETHER_GRADIENT_SEED='off'):
            b=neo['calculate'](copy.deepcopy(q))
        self.assertFalse(a['acceleration']['realGammaOrbitals'])
        self.assertTrue(b['acceleration']['realGammaOrbitals'])
        self.assertFalse(a['acceleration']['realGammaGradient'])
        self.assertTrue(b['acceleration']['realGammaGradient'])
        self.assertFalse(b['acceleration']['smallGammaStream'])
        self.assertEqual(b['acceleration']['isotopeSeedHits'],0)
        self.assertEqual(a['fftMesh'],b['fftMesh'])
        self.assertTrue(a['converged'] and b['converged'])
        for s in ('clamped','H','D'):
            self.assertEqual(len(a[s]['trace']),len(b[s]['trace']))
            self.assertLess(abs(a[s]['energyHa']-b[s]['energyHa']),1e-10)
            np.testing.assert_allclose(a[s]['gradientHaBohr'],b[s]['gradientHaBohr'],atol=1e-10,rtol=0.)
            np.testing.assert_allclose(a[s]['points'][0]['energiesEV'],b[s]['points'][0]['energiesEV'],atol=1e-8,rtol=0.)
            self.assertLess(b[s]['nuclearResidualHa'],1e-8)


if __name__=='__main__':
    unittest.main()
