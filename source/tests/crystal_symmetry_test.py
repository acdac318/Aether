"""Symmetry and reciprocal orbit checks, without electronic energies."""
from importlib.util import find_spec
from pathlib import Path
import runpy
import json
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
engine=runpy.run_path(str(ROOT/'bridge/crystal_symmetry.py'))
calculate=engine['calculate']


def diamond():
    return json.loads((ROOT/'examples/crystal-symmetry.json').read_text('utf-8'))


def atom(el,xyz):
    return dict(el=el,x=float(xyz[0]),y=float(xyz[1]),z=float(xyz[2]))


class Tests(unittest.TestCase):
    def test_refined_translation_retains_original_tolerance(self):
        # Fixing the first site initially doubles the relative error on
        # the other one. At the fitted translation both residuals are 2e.
        tol=1.e-5
        for e,count in ((.4*tol,8),(.6*tol,4)):
            sites=[atom('H',[e,0,0]),atom('O',[.5-e,.6,.8])]
            for order in (sites,sites[::-1]):
                q=dict(diamond(),cell=np.diag([1.,1.2,1.6]).tolist(),atoms=order,
                       toleranceA=tol,crossCheck='none')
                r=calculate(q)
                self.assertEqual(r['rotationCount'],count)
                self.assertLessEqual(max(op['siteErrorA'] for op in r['operations']),tol)
                self.assertEqual(any(op['rotation'][0][0]==-1 for op in r['operations']),count==8)

    def test_returned_translation_preserves_cartesian_tolerance(self):
        # Snapping a nearly integral translation in a long cell would move
        # one atom outside the tolerance in the returned operation.
        a=np.diag([1000.,900.,800.])
        x=np.array([[4.30e-10,0.,0.],[500.-5.20e-10,450.,400.]])
        q=dict(diamond(),cell=a.tolist(),atoms=[atom('H',x[0]),atom('O',x[1])],
               toleranceA=1.e-9,crossCheck='none')
        r=calculate(q)
        self.assertEqual(r['rotationCount'],8)
        f=x@np.linalg.inv(a)
        for op in r['operations']:
            d=f@op['rotation']+op['translation']-f
            actual=np.linalg.norm((d-np.rint(d))@a,axis=1).max()
            self.assertLessEqual(actual,q['toleranceA'])
            self.assertAlmostEqual(actual,op['siteErrorA'],places=14)

    def test_generator_proof_checks_entire_permutations(self):
        eye=np.eye(3,dtype=np.int64)
        group=[(eye,None,np.roll(np.arange(6),i),0.,0.) for i in range(6)]
        engine['_verify_closure'](group)
        for broken in (group[1:],group[:-1]):
            with self.assertRaisesRegex(ValueError,'Inconsistent'):
                engine['_verify_closure'](broken)
        group[-1][2][[2,3]]=group[-1][2][[3,2]]
        with self.assertRaisesRegex(ValueError,'Inconsistent'):
            engine['_verify_closure'](group)

    def test_shifted_mesh_matches_explicit_full_action(self):
        ops=engine['operations'](np.asarray(diamond()['cell']),np.array([[0.,0.,0.],[.25]*3]),
                                 np.array([0,1]),1.e-6)
        for n,shift,tr in (([7,6,7],[0,1,0],True),([5,5,5],[1,1,1],False),
                           ([1,1,1],[0,0,0],True),([6,4,8],[1,0,1],False)):
            ir,links,points,retained,_=engine['orbit_mesh'](ops,np.array(n),np.array(shift),tr)
            images=[]
            for rot,*_ in ops:
                for sign in ((1,-1) if tr else (1,)):
                    grid=(points@np.linalg.inv(rot).T)*sign*n-.5*np.array(shift)
                    if np.max(abs(grid-np.rint(grid)))<1.e-10:
                        images.append(np.ravel_multi_index((np.rint(grid).astype(int)%n).T,n))
            reps=np.asarray([v['fullIndex'] for v in ir])
            np.testing.assert_array_equal(reps[links],np.min(images,axis=0))

    def test_crowded_motif_and_labels(self):
        # Two distinct sites in the narrow interval between 3R and 4R.
        q=dict(diamond(),cell=np.eye(3).tolist(),toleranceA=1.e-4,crossCheck='none',
               atoms=[atom('H',[0,0,0]),atom('H',[.00036,0,0])])
        self.assertEqual(calculate(q)['siteOrbits'],[[1,2]])
        self.assertEqual(calculate(dict(q,labels=['H','D']))['siteOrbits'],[[1],[2]])

    def test_diamond(self):
        r=calculate(diamond())
        self.assertEqual(len(r['operations']),48)
        self.assertEqual(r['siteOrbits'],[[1,2]])
        self.assertEqual(len(r['irreducibleK']),29)
        self.assertEqual(r['weightSum'],1.)
        self.assertEqual(sum(v['multiplicity'] for v in r['irreducibleK']),512)
        self.assertTrue(any(v['permutation']==[2,1] and np.linalg.norm(v['translation'])>1e-4 for v in r['operations']))
        json.dumps(r,allow_nan=False)
        # Unique test function: symmetrized nearest lattice shell.
        g=np.indices(r['mesh']).reshape(3,-1).T/8
        k=np.array([v['k'] for v in r['irreducibleK']])
        w=np.array([v['weight'] for v in r['irreducibleK']])
        def shell(q):
            a=2*np.pi*q
            return np.exp(.37*(np.cos(a)+np.cos(a-np.roll(a,1,axis=1))).sum(axis=1))
        np.testing.assert_allclose(shell(k)[r['fullToIrreducible']],shell(g),atol=1e-12)
        self.assertAlmostEqual(shell(k)@w,float(shell(g).mean()),places=12)

    def test_cell_translations(self):
        pos=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
        p=np.vstack([pos,pos+.25])
        q=dict(diamond(),cell=(np.eye(3)*4).tolist(),atoms=[atom('C',4*x) for x in p],crossCheck='none')
        r=calculate(q)
        self.assertEqual(len(r['operations']),192)
        self.assertEqual(len(r['siteOrbits']),1)
        self.assertEqual(r['rotationCount'],48)
        self.assertEqual(len(r['irreducibleK']),35)
        # Conventional cubic reciprocal orbits use sorted absolute coordinates.
        k=np.indices([8]*3).reshape(3,-1).T
        labels=np.sort(np.minimum(k,8-k),axis=1)
        for group in range(35):
            self.assertEqual(len(np.unique(labels[np.asarray(r['fullToIrreducible'])==group],axis=0)),1)

    def test_shift_and_site_labels(self):
        q=dict(diamond(),shift=[1,0,1],mesh=[6,5,4],labels=['a','b'])
        r=calculate(q)
        self.assertEqual(r['rotationCount'],24)
        self.assertEqual(r['siteOrbits'],[[1],[2]])
        self.assertLess(len(r['reciprocalOperators']),24)
        self.assertEqual(r['weightSum'],1.)
        for k in r['irreducibleK']:
            p=np.array(k['k'])*q['mesh']-.5*np.array(q['shift'])
            np.testing.assert_allclose(p,np.rint(p),atol=1e-12)

    def test_hidden_integer_rotations(self):
        q=dict(diamond(),cell=[[3,0,0],[6,3,0],[0,0,3]],atoms=[atom('C',[.5,.5,.5])],crossCheck='none')
        r=calculate(q)
        self.assertEqual(r['rotationCount'],48)
        self.assertTrue(any(np.max(np.abs(v['rotation']))>1 for v in r['operations']))
        self.assertEqual(len(r['irreducibleK']),35)

    def test_time_reversal(self):
        q=dict(diamond(),atoms=[atom('C',[0,0,0]),atom('O',[.2,.37,.721])],mesh=[3]*3,
               cell=[[3.,0,0],[.2,3.8,0],[.31,.45,4.52]],crossCheck='none')
        self.assertEqual(len(calculate(q)['irreducibleK']),14)
        self.assertEqual(len(calculate(dict(q,timeReversal=False))['irreducibleK']),27)

    @unittest.skipUnless(find_spec('pyscf'),'Optional PySCF native geometry verification')
    def test_reference(self):
        for opts in ({},dict(labels=['a','b'],mesh=[6,5,4],shift=[1,0,1])):
            r=calculate(dict(diamond(),crossCheck='pyscf',**opts))
            self.assertEqual(r['verification']['status'],'matched',r['verification'])

    def test_inputs(self):
        q=diamond()
        for bad in (dict(mesh=[0,1,1]),dict(atoms=q['atoms']*2),dict(shift=[0,0,2]),
                    dict(labels=['x']),dict(cell=np.zeros((3,3)).tolist())):
            with self.assertRaises(ValueError):calculate(dict(q,**bad))


if __name__=='__main__':unittest.main()
