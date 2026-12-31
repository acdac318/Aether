"""Kinetic lattice continuity and analytic derivatives on a skew cell."""
from pathlib import Path
import copy
import os
import runpy
import unittest

import numpy as np
from pyscf import lib
from pyscf.pbc import gto

root=Path(__file__).resolve().parents[1]
grad=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


def system():
    return dict(kind='periodicNEO',cores=1,sites=[1,2],toleranceHa=1.e-10,
                gradient=True,kineticLattice='overlap',fftMesh=[43]*3,memoryMB=1536,
                bands=dict(atoms=[dict(el='H',x=.21,y=.28,z=.22),dict(el='H',x=1.13,y=.29,z=.236)],
                           mesh=[1]*3,cell=[[2.60,-.10,.18],[.04,2.71,-.07],[.02,.16,2.68]],
                           precision=1.e-4,basis='gth-szv'))


class Kinetic(unittest.TestCase):
    def test_opt_in_only(self):
        q=system()
        self.assertEqual(neo['validate'](q)[0]['kineticLattice'],'overlap')
        for opt in [dict(kineticLattice=True),dict(kineticLattice='other'),
                    dict(edgeMesh=[2]*3),dict(bareHydrogen=True,gradient=False)]:
            with self.assertRaises(ValueError):
                neo['validate']({**q,**opt})
        del q['kineticLattice']
        self.assertNotIn('kineticLattice',neo['validate'](q)[0])

    def test_lattice_and_derivative(self):
        b=system()['bands']
        def make(h):
            a=[('H',[.21,.28,.22]),('H',[1.13+h*lib.param.BOHR,.29,.236])]
            return gto.Cell(a=b['cell'],atom=a,unit='Angstrom',basis='gth-szv',pseudo='gth-pade',
                            precision=1.e-4,verbose=0).build()
        c=make(0.)
        saved=c.rcut,c.precision,tuple(c.mesh)
        t=grad['overlap_cell'](c)
        self.assertGreater(t.rcut,c.rcut)
        k=c.make_kpts([3,1,1])
        dt=-np.asarray(t.pbc_intor('int1e_ipkin',comp=3,kpts=k))[:,0,1,0]
        self.assertEqual(saved,(c.rcut,c.precision,tuple(c.mesh)))
        h=1.e-4
        plus,minus=[np.asarray(grad['overlap_cell'](make(z)).pbc_intor('int1e_kin',hermi=1,kpts=k))[:,1,0]
                    for z in (h,-h)]
        np.testing.assert_allclose(dt,(plus-minus)/(2*h),rtol=0,atol=2.e-8)

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Periodic solver')
    def test_displaced_cell(self):
        q=system()
        state=neo['calculate'](copy.deepcopy(q))
        self.assertEqual(state['settings']['kineticLattice'],'overlap')
        displacements=[]
        for h in (.001,.0005):
            pair=[]
            for sign in (-1,1):
                other=copy.deepcopy(q)
                other['bands']['atoms'][1]['x']+=sign*h*neo['BOHR_A']
                pair.append(neo['calculate'](dict(other,gradient=False,aoMode='reciprocal')))
            displacements.append({s:(pair[1][s]['energyHa']-pair[0][s]['energyHa'])/(2*h)
                                  for s in ('clamped','H','D')})
        for s in displacements[0]:
            value=(4*displacements[1][s]-displacements[0][s])/3
            self.assertLess(abs(value-state[s]['gradientHaBohr'][1][0]),1.e-8)
