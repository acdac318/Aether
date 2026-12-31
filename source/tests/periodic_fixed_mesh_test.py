"""Inversion and lattice invalidation in local periodic NEO gradients."""
from pathlib import Path
import json, os, runpy, unittest
from unittest.mock import patch
import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
gradient=runpy.run_path(str(root/'bridge/periodic_gradient.py'))

class MeshTest(unittest.TestCase):
    def test_inversion_guard(self):
        for shape in [(3,5,7),(1,1,3),(3,1,5)]:
            g=np.stack(np.meshgrid(*(np.fft.fftfreq(n)*n for n in shape), indexing='ij'),axis=-1)
            g2=((g[...,0]+2*g[...,1]-g[...,2])**2+(g*g).sum(-1)).ravel()
            radial=neo['RadialField'](shape,1.,[0],[.3,.5],g2,None,None,None,half=True)
            ids=gradient['_force_indices'](radial,g2)
            np.testing.assert_array_equal(radial.g2[ids],g2)
            g2[-1]=np.nextafter(g2[-1],np.inf)
            self.assertIsNone(gradient['_force_indices'](radial,g2))

    @patch.dict(os.environ,AETHER_FIXED_MESH='auto',AETHER_NEO_GRADIENT='1')
    def test_fixed_cell(self):
        try:
            import pyscf
        except ImportError:
            self.skipTest('PySCF unavailable')
        if pyscf.__version__!='2.15.1':
            self.skipTest('mesh reuse restricted to PySCF 2.15.1')
        spec=json.loads((root/'examples/periodic-opt.json').read_text('utf8'))
        spec.update(optimization=None,cores=1)
        spec['bands'].update(cell=(np.eye(3)*3.08).tolist(),precision=1e-4)
        cache={}
        def point(memo):
            return neo['_solve'](*neo['validate'](spec), fixed_mesh=memo)
        first=point(cache)
        original=cache['kernel']
        spec['bands']['atoms'][1]['z']+=.04
        second=point(cache)
        self.assertIs(original,cache['kernel'])
        self.assertNotEqual(first['H']['energyHa'],second['H']['energyHa'])
        cold=point(None)
        for state in ('clamped','H','D'):
            self.assertEqual(second[state],cold[state])
        spec['bands']['cell'][2][2]+=.01
        point(cache)
        self.assertIsNot(cache['kernel'],original)
        old=cache['kernel']
        spec['exponents'][1]+=0.1
        point(cache)
        self.assertIsNot(old,cache['kernel'])
        with patch.dict(os.environ,AETHER_FIXED_MESH='off'):
            point(cache)
        self.assertFalse(cache)

    def test_fixed_shells_and_derivatives(self):
        try:
            from pyscf.pbc import gto
            from pyscf.gto.ft_ao import ft_ao
        except ImportError:
            self.skipTest('PySCF unavailable')
        # The folded coefficients and centre derivatives must agree
        # exactly, including p orbitals. Coarse grids test aliases only.
        xyz=np.array([[1.2,1.3,1.2],[1.9,1.3,1.8],[.45,1.3,1.8]])
        def build(centers):
            return gto.Cell(a=[[3.25,0,0],[.15,3.34,0],[-.02,.11,3.33]],
                atom=list(zip(['O','H','H'],centers.tolist())),basis='gth-szv',
                pseudo='gth-pade',precision=1e-4,verbose=0).build()
        grid=(13,15,17)
        k=np.zeros((1,3))
        info=neo['bloch']['reciprocal_grid'](build(xyz),k,grid,1536)
        cache=dict(reciprocal=info)
        for moved in [[],[1],[0],[2],[1,2],[0,2],[]]:
            centers=xyz.copy()
            centers[moved,0]+=.02
            cell=build(centers)
            with patch('pyscf.gto.ft_ao.ft_ao',wraps=ft_ao) as spy:
                plan=neo['_gamma_real_plan'](cell,grid,info,fixed_mesh=cache)
                section=spy.call_args.kwargs.get('shls_slice')
                if moved and len(moved)<3 and moved!=[0,2]:
                    bounds=cell.aoslice_by_atom()
                    self.assertEqual(section,(bounds[moved[0],0],bounds[moved[-1],1]))
                else:
                    self.assertIsNone(section)
            cold=neo['_gamma_real_plan'](cell,grid,info)
            for derivatives in (False,True):
                args=(cell,k,grid,info,derivatives)
                hot=next(plan['evaluate'](*args))
                reference=next(cold['evaluate'](*args))
                np.testing.assert_array_equal(hot,reference)
        self.assertEqual(len(cache['samples'][1]),4)
