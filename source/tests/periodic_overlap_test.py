"""Check the actual overlap derivative, including distant lattice images."""
from pathlib import Path
import copy
import os
import runpy
import unittest

import numpy as np
from pyscf import lib
from pyscf.pbc import gto, scf

root=Path(__file__).resolve().parents[1]
forces=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


def system():
    return dict(kind='periodicNEO',cores=1,memoryMB=1536,sites=[1,2],gradient=True,
                fftMesh=[43]*3,toleranceHa=1.e-10,
                bands=dict(atoms=[dict(el='H',x=.21,y=.28,z=.22),dict(el='H',x=.27,y=.23,z=1.55)],
                           cell=[[2.65,0.,0.],[.14,2.69,0.],[.12,-.10,2.66]],
                           mesh=[1]*3,precision=1.e-4,basis='gth-szv'))


class PulayImages(unittest.TestCase):
    def test_bloch_overlap(self):
        b=system()['bands']
        def make(d):
            a=b['atoms']
            return gto.Cell(atom=[('H',(.21,.28,.22)),('H',(.27,.23,1.55+lib.param.BOHR*d))],
                            a=b['cell'],precision=b['precision'],basis=b['basis'],
                            pseudo='gth-pade',unit='Angstrom',verbose=0).build()
        with lib.with_omp_threads(1):
            cell=make(0.)
            k=cell.make_kpts([1,1,3])
            settings=(cell.precision,cell.rcut,tuple(cell.mesh))
            ds=-np.asarray(forces['_overlap_derivative'](cell,k))[:,2,1,0]
            self.assertEqual(settings,(cell.precision,cell.rcut,tuple(cell.mesh)))
            h=1.e-4
            plus,minus=[np.asarray(scf.hf.get_ovlp(make(dx),k))[:,1,0] for dx in (h,-h)]
            np.testing.assert_allclose(ds,(plus-minus)/(2*h),atol=3.e-9,rtol=0.)

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Full periodic SCF')
    def test_mobile_ion(self):
        job=system()
        ref=neo['calculate'](copy.deepcopy(job))
        h=.0005
        results=[]
        for dx in (h,-h):
            q=copy.deepcopy(job)
            q['bands']['atoms'][1]['z']+=dx*neo['BOHR_A']
            results.append(neo['calculate'](dict(q,gradient=False,aoMode='reciprocal')))
        for state in ('clamped','H','D'):
            plus,minus=[r[state]['energyHa'] for r in results]
            g=ref[state]['gradientHaBohr'][1][2]
            self.assertLess(abs(g-(plus-minus)/(2*h)),1.e-9)


if __name__=='__main__':
    unittest.main()
