"""Reference checks for Aether's selected CI and replica estimator."""
import itertools
import json
import os
from pathlib import Path
import runpy
import unittest

for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from pyscf import ao2mo, fci, lib

lib.num_threads(1)
ROOT = Path(__file__).resolve().parents[1]
ci = runpy.run_path(str(ROOT/'bridge/selected_ci.py'))
calculate = ci['calculate']
MODEL = ci['Determinants']
Budget = ci['Budget']
EXAMPLE = json.loads((ROOT/'examples/selected-ci.json').read_text(encoding='utf-8'))


class HamiltonianTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        n = 4
        na,nb = (2,1)
        rng = np.random.default_rng(116)
        m = n*(n+1)//2
        h = rng.normal(size=(n,n))
        h += h.T
        g = rng.normal(size=(m,m))
        eri = ao2mo.restore(1,g+g.T,n)
        dets = [int(a) | (int(b)<<n) for a,b in itertools.product(
            fci.cistring.make_strings(range(n),na), fci.cistring.make_strings(range(n),nb))]
        addr, matrix = fci.direct_spin1.pspace(h,eri,n,(na,nb),np=len(dets))
        order = np.argsort(addr)
        cls.h, cls.eri, cls.dets = h,eri,dets
        cls.matrix = matrix[np.ix_(order,order)]
        cls.n, cls.sector = n,(na,nb)

    def model(self, size):
        obj = MODEL(self.h,self.eri,self.sector,Budget(1024,30))
        obj.grow(self.dets[:size])
        return obj

    def test_slater_condon_and_spin(self):
        model = self.model(len(self.dets))
        matrix = np.diag([model.diagonal(d) for d in self.dets])
        matrix[model.rows,model.cols] = model.values
        matrix[model.cols,model.rows] = model.values
        np.testing.assert_allclose(matrix,self.matrix,rtol=0,atol=1e-12)
        e,c,err,_ = model.ground()
        self.assertAlmostEqual(e,np.linalg.eigvalsh(self.matrix)[0],places=11)
        self.assertLess(err,1e-11)
        reference = fci.spin_op.spin_square0(c,self.n,self.sector)[0]
        self.assertAlmostEqual(ci['spin_squared'](self.dets,c,self.n,.5),reference,places=12)

    def test_selection_and_exact_en(self):
        size = 7
        model = self.model(size)
        e,c,_,_ = model.ground()
        weighted = self.matrix[size:,:size]*c
        denom = e - np.diag(self.matrix)[size:]
        terms = weighted.sum(axis=1)**2/denom
        exact,err,meta = model.pt2(e,c,0,10,2,9)
        self.assertAlmostEqual(exact,terms.sum(),places=12)
        self.assertEqual(err,0)
        self.assertEqual(meta['independentPairs'],0)
        for variant,score in [('cipsi',abs(terms)),('shci',abs(weighted).max(axis=1))]:
            chosen,eligible = model.select(e,c,0.1,variant,4)
            self.assertEqual(chosen,[self.dets[i+size] for i in np.argsort(-score) if score[i]>=0.1][:4])
            self.assertEqual(eligible,int((score>=.1).sum()))

    def test_replica_cross_terms(self):
        model = self.model(7)
        e,c,_,_ = model.ground()
        exact = model.pt2(e,c,0,10,2,9)[0]
        estimate,se,meta = model.pt2(e,c,.4,1000,600,754)
        self.assertGreater(se,0)
        self.assertGreater(meta['deterministicTargets'],0)
        self.assertGreater(meta['sampledTargets'],0)
        self.assertLess(abs(estimate-exact),6*se)
        self.assertEqual((estimate,se,meta), model.pt2(e,c,.4,1000,600,754))

    def test_degenerate_pt2_is_not_reported(self):
        model = MODEL(np.array([[0.,1.],[1.,0.]]),np.zeros((2,)*4),(1,0),Budget(16,10))
        model.grow([1])
        delta,err,meta = model.pt2(0,np.ones(1),0,1,2,1)
        self.assertIsNone(delta)
        self.assertIsNone(err)
        self.assertIn('Degenerate',meta['reason'])

    def test_replica_boundary_and_zero_weight(self):
        # A contribution on the split boundary must enter exactly once.
        h = np.array([[0.,0.,.5,.1],[0.,1.,.1,.2],[.5,.1,2.,0.],[.1,.2,0.,3.]])
        model = MODEL(h,np.zeros((4,)*4),(1,0),Budget(16,10))
        model.grow([1,2])
        delta,err,meta = model.pt2(0,np.array([1.,0.]),.5,20,5,7)
        self.assertAlmostEqual(delta,-.25/2-.01/3,places=14)
        self.assertAlmostEqual(err,0,places=14)
        self.assertEqual((meta['deterministicTargets'],meta['sampledTargets']),(1,1))
        with self.assertRaisesRegex(ValueError,'memoryMB'):
            model.pt2(0,np.array([1.,0.]),.5,20,1000000,7)


class MolecularTests(unittest.TestCase):
    def test_stretched_n2(self):
        result = calculate(EXAMPLE)
        json.dumps(result,allow_nan=False)
        self.assertTrue(result['selectionConverged'])
        self.assertLess(result['determinants'],result['spaceDimension'])
        self.assertEqual(result['spaceDimension'],400)
        self.assertLess(result['residualHa'],1e-8)
        self.assertLess(abs(result['correctedErrorHa']),.001)
        self.assertGreaterEqual(result['variationalErrorHa'],-1e-9)
        entries = result['table']['rows']
        self.assertTrue(all(b[2] <= a[2]+1e-9 and b[1]>a[1] for a,b in zip(entries,entries[1:])))
        print('N2', {k:result[k] for k in ('determinants','iterations','variationalEnergyHa','pt2Ha','pt2StdErrHa',
                                             'exactEnergyHa','correctedErrorHa','residualHa','spinSquared')})

    def test_open_shell_permuted_cipsi(self):
        atoms = [dict(el='H',x=x,y=0,z=0) for x in (-1.1,0.,.8)]
        spec = dict(kind='selectedCI',variant='cipsi',activeElectrons=3,activeOrbitals=3,
                    activeMOIndices=[3,1,2],multiplicity=2,atoms=atoms,selectionThresholdHa=0,compareCASCI=True)
        res = calculate(spec)
        self.assertEqual(res['reference'],'ROHF')
        self.assertAlmostEqual(res['variationalErrorHa'],0,places=10)
        self.assertAlmostEqual(res['spinSquared'],.75,places=10)
        self.assertAlmostEqual(res['pt2Ha'],0,places=10)
        stopped = calculate(dict(spec,maxDeterminants=1))
        self.assertFalse(stopped['selectionConverged'])
        self.assertEqual(stopped['termination'],'determinant budget')
        self.assertAlmostEqual(stopped['variationalEnergyHa'],stopped['referenceEnergyHa'],places=9)

    def test_tight_n2_against_casci(self):
        for variant,threshold in (('shci',.0005),('cipsi',0.)):
            with self.subTest(variant=variant):
                result = calculate(dict(EXAMPLE,variant=variant,selectionThresholdHa=threshold,pt2ThresholdHa=0))
                self.assertTrue(result['selectionConverged'])
                self.assertEqual(result['pt2StdErrHa'],0)
                self.assertLess(abs(result['correctedErrorHa']),1e-6)
                self.assertLess(abs(result['variationalErrorHa']),1e-5)
                self.assertLess(abs(result['spinSquared']-result['exactSpinSquared']),1e-4)

    def test_reject_invalid_settings(self):
        for changes in (dict(variant='fake'),dict(seed=-1),dict(pt2ThresholdHa=float('nan')),
                        dict(cores=0),dict(basis='../sto-3g'),dict(activeElectrons=5),dict(activeOrbitals=1),
                        dict(replicas=1),dict(unknownOption=True)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                calculate(dict(EXAMPLE,**changes))
        with self.assertRaisesRegex(ValueError,'memoryMB'):
            MODEL(np.zeros((12,12)),np.zeros((12,)*4),(6,6),Budget(1,10))


if __name__ == '__main__':
    unittest.main()
