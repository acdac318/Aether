"""Internal-coordinate inverse curvature and exact H/D force contractions."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, scf, __version__

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
module = calculate.__globals__['_engine']('neo_geometry.py')
scope = module['calculate'].__globals__


def spec(ammonia=False):
    rows = [('H', .94,0.,-.36), ('N',.04,.06,.03), ('H',-.47,.87,-.33), ('H',-.51,-.8,-.34)] if ammonia else [
        ('O',0.,0.,0.), ('H',.04,.768,.586), ('H',-.02,-.77,.592)]
    return dict(kind='NEO-HF', neoOptimize=True, steps=45, cores=1, memoryMB=768,
                basis='cc-pvdz' if ammonia else '6-31g**',
                atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in rows],
                nuclei=[dict(atom=i,isotope='D' if i==3 else 'H')
                        for i,(e,*_) in enumerate(rows,1) if e=='H'])


class Valence(unittest.TestCase):
    def test_metric_jacobian(self):
        # Finite differences of internal coordinates provide an independent
        # check of both the analytic rows and the pseudoinverse convention.
        for ammonia in (False,True):
            atoms=spec(ammonia)['atoms']
            mol=gto.M(atom=[(a['el'],[a[k] for k in 'xyz']) for a in atoms],
                      basis='sto-3g',verbose=0)
            z=mol.atom_charges()
            xyz=mol.atom_coords()
            def internal(x):
                v=x[z==1]-x[z.argmax()]
                r=np.linalg.norm(v,axis=1)
                u=v/r[:,None]
                return np.r_[r,np.arccos((u@u.T)[np.tril_indices(len(v),-1)])]
            h=1.e-5
            b=np.array([(internal(xyz+h*t)-internal(xyz-h*t))/(2*h)
                        for t in np.eye(xyz.size).reshape(-1,len(xyz),3)]).T
            inv=scope['_valence_metric'](mol,np.zeros(xyz.size))
            self.assertGreater(np.linalg.eigvalsh(inv).min(),0.)
            self.assertIsNone(scope['_valence_metric'](mol,np.ones(xyz.size)))
            np.testing.assert_allclose(b@inv@b.T,np.diag([2.]*(len(z)-1)+[7.]*(len(b)-len(z)+1)),
                                       rtol=0,atol=2.e-9)
            translations=np.tile(np.eye(3),(len(z),1))
            np.testing.assert_allclose(inv@translations,translations,atol=1.e-13,rtol=0)

    def test_singular_and_unrelated(self):
        for atoms in ('H 0 0 -1;O 0 0 0;H 0 0 1','Li 0 0 0;H 0 0 1.7',
                      'O 0 0 0;H .04 0 0;H 0 1 0',
                      'N 0 0 0;H 1 0 0;H -.5 .866 0;H -.5 -.866 0'):
            m=gto.M(atom=atoms,basis='sto-3g',verbose=0)
            self.assertIsNone(scope['_valence_metric'](m,np.zeros(m.natm*3)))


@unittest.skipUnless(__version__=='2.15.1' and hasattr(scf.hf.RHF,'check_linear_dependency'),'PySCF reference')
@patch.dict(os.environ, AETHER_NEO_POLAR_DIIS='auto', AETHER_OPT_METRIC='auto', AETHER_NEO_OPT_PATH='auto',
            AETHER_JOINT_NEO='1', AETHER_NEO_JOINT_GEOMETRY='1')
class Forces(unittest.TestCase):
    def test_mixed_sites(self):
        analytic=scope['analytic']
        translate=scope['jobs']['_translation_gradient']
        for ammonia in (False,True):
            q=spec(ammonia)
            actual=[]
            def partial(*args,**kwargs):
                g=translate(*args,**kwargs)
                if g is not None:
                    actual.append(g.copy())
                return g
            def checked(state,options):
                with patch.dict(os.environ,AETHER_HF_GRADIENT='full'):
                    full,parts=analytic(state,options)
                with patch.dict(os.environ,AETHER_HF_GRADIENT='auto'):
                    g,terms=analytic(state,options)
                np.testing.assert_allclose(g,full,atol=2.e-11,rtol=0)
                for k in parts:
                    np.testing.assert_allclose(terms[k],parts[k],atol=2.e-11,rtol=0)
                if np.max(abs(g))<=scope['TOLERANCE']:
                    np.testing.assert_array_equal(terms['electronicPointReference'],parts['electronicPointReference'])
                return g,terms
            with lib.with_omp_threads(1), patch.dict(scope,analytic=checked), patch.dict(scope['jobs'],_translation_gradient=partial):
                result=calculate(copy.deepcopy(q),advanced=True)
            geo=result['neoGeometry']
            self.assertEqual(len(actual),len(geo['frames']))
            self.assertEqual(geo['clampedPath']['metric'],'valence')
            self.assertLessEqual(result['maxGradientHaBohr'],geo['toleranceHaBohr'])
            self.assertEqual(result['trace'][-1]['stage'],'full-verification')
            self.assertEqual(geo['evaluations'],len(geo['frames'])+geo['rejectedEvaluations'])


if __name__=='__main__':
    unittest.main()
