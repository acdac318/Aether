"""Small deterministic controls. No proprietary files or binaries required."""
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto
from pyscf.tools import molden

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
from orca_density import Densities, occupied, from_molden, subspace_overlap, bond_force


def model(z=1., cart=False):
    mol = gto.M(atom=[('H',(0,0,0)),('F',(0,0,z))],basis='6-31+g*',cart=cart,verbose=0)
    s = mol.intor_symmetric('int1e_ovlp')
    e,u = np.linalg.eigh(s)
    return mol,u/np.sqrt(e)


def fixtures(cart=False):
    mol,c = model(cart=cart)
    ref = occupied(mol,c[:,:5],charge=0,multiplicity=1)
    first = occupied(mol,c[:,:6],c[:,:5],charge=-1,multiplicity=2)
    other = occupied(mol,c[:,:6],c[:,2:7],charge=-1,multiplicity=2)
    return ref,first,other


class SharedDensity(unittest.TestCase):
    def test_fixed_geometry_seed_diagnostics_are_not_a_target_state_certification(self):
        ref,a,b = fixtures()
        trial = Densities(ref,dict(forward=a,reverse=a,other=b))
        args = ([-3.]*3,6*np.eye(3),[(8,)*3,(12,)*3],{'fragment':[0]})
        report = trial.convergence(*args,compare_to='forward')
        fine = report['runs'][-1]['absoluteDifferences']
        self.assertEqual(fine['reverse']['densityElectrons'],0.)
        self.assertGreater(fine['other']['densityElectrons'],.01)
        self.assertGreater(fine['other']['spinElectrons'],.01)
        self.assertIsNone(report['comparisons']['other']['targetStateVerified'])
        self.assertIsNone(report['comparisons']['reverse']['regionsWithinTolerance'])
        self.assertLess(report['comparisons']['other']['orbitals']['beta']['determinantMagnitude'],1.e-8)
        with self.assertRaises(ValueError):
            Densities(ref,dict(a=a,b=ref)).convergence(*args,compare_to='a')
        with self.assertRaises(ValueError):
            trial.convergence(*args,compare_to='bad')

    def test_shared_against_independent_density_matrices(self):
        for cart in [False,True]:
            ref,a,b = fixtures(cart)
            calc = Densities(ref,dict(a=a,b=b))
            xyz = np.random.default_rng(620).normal(size=(131,3))
            ao = ref.mol.eval_gto('GTOval_cart' if cart else 'GTOval_sph',xyz)
            result = calc.evaluate(ao)
            calc.tile_rows = 24
            np.testing.assert_allclose(result,calc.evaluate(ao),atol=2e-13,rtol=1e-13)
            for j,w in enumerate([a,b]):
                da,db = (x@x.T for x in (w.alpha,w.beta))
                for k,dm in enumerate([da+db-2*ref.alpha@ref.alpha.T,da-db]):
                    expected = np.einsum('gi,ij,gj->g',ao,dm,ao)
                    np.testing.assert_allclose(result[:,j,k],expected,atol=2e-13,rtol=1e-13)
            self.assertAlmostEqual(a.spin_squared,.75,places=11)
            self.assertAlmostEqual(b.spin_squared,1.75,places=11)

    def test_molden_roundtrip_and_checksum(self):
        mol,c = model()
        with tempfile.TemporaryDirectory() as tmp:
            for spin in [0,1]:
                path = Path(tmp)/'test.molden.input'
                with path.open('w') as f:
                    molden.header(mol,f)
                    molden.orbital_coeff(mol,f,c,occ=(2-spin)*(np.arange(mol.nao)<5+spin))
                    if spin:
                        molden.orbital_coeff(mol,f,c,spin='Beta',occ=1*(np.arange(mol.nao)<5))
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                kw = dict(charge=-spin,multiplicity=1+spin)
                state = from_molden(path,**kw,expected_sha256=digest,expected_ao=mol.nao)
                np.testing.assert_allclose(state.alpha,c[:,:5+spin],rtol=0,atol=1e-13)
                np.testing.assert_allclose(state.beta,c[:,:5],rtol=0,atol=1e-13)
                self.assertEqual(state.source_sha256,digest)
                with self.assertRaisesRegex(ValueError,'checksum'):
                    from_molden(path,**kw,expected_sha256='0'*64)
                with self.assertRaisesRegex(ValueError,'number of AOs'):
                    from_molden(path,**kw,expected_ao=mol.nao+1)

    def test_box_integration_and_partition(self):
        ref,a,b = fixtures()
        calc = Densities(ref,dict(first=a,second=b))
        args = [-2]*3, [[4.,0,.2],[0,5,0],[0,0,6]], (10,10,20), {'fragment':[0]}
        with patch.object(ref.mol,'eval_gto',wraps=ref.mol.eval_gto) as ao:
            x = calc.integrate(*args,block=333)
            self.assertEqual(ao.call_count,7)
        y = calc.integrate(*args,block=2000)
        for key in x['targets']:
            for k in ['deltaElectrons','spinElectrons']:
                values = x['targets'][key]
                self.assertAlmostEqual(values[k],y['targets'][key][k],places=12)
                self.assertAlmostEqual(sum(t[k] for t in values['regions'].values()),values[k],places=12)
        with self.assertRaisesRegex(ValueError,'Overlapping'):
            calc.integrate(*args[:3],dict(a=[0],b=[0]))
        with self.assertRaises(TimeoutError):
            calc.integrate(*args,timeout=1e-15)

    def test_orbital_rotation_and_moving_centres(self):
        ref,a,b = fixtures()
        same = occupied(a.mol,-a.alpha[:,::-1],a.beta[:,::-1],charge=-1,multiplicity=2)
        self.assertAlmostEqual(subspace_overlap(a,same)['alpha']['determinantMagnitude'],1,places=11)
        self.assertLess(subspace_overlap(a,b)['beta']['determinantMagnitude'],1e-11)
        mol,c = model(1.0001)
        other = occupied(mol,c[:,:6],c[:,:5],charge=-1,multiplicity=2)
        self.assertTrue(np.isfinite(subspace_overlap(a,other)['alpha']['principalCosines']).all())
        with self.assertRaisesRegex(ValueError,'identical coordinates'):
            Densities(ref,dict(moved=other))
        with self.assertRaisesRegex(ValueError,'sector'):
            subspace_overlap(ref,a)

    def test_reject_invalid_wavefunctions_and_mutation(self):
        ref,a,b = fixtures()
        with self.assertRaisesRegex(ValueError,'Electron count'):
            occupied(a.mol,a.alpha,a.beta,charge=-1,multiplicity=1)
        with self.assertRaisesRegex(ValueError,'normalization'):
            occupied(a.mol,a.alpha*1.01,a.beta,charge=-1,multiplicity=2)
        with self.assertRaisesRegex(ValueError,'real'):
            occupied(a.mol,a.alpha*1j,a.beta,charge=-1,multiplicity=2)
        calc = Densities(ref,dict(a=a))
        with self.assertRaises(ValueError):
            calc.evaluate(np.full((8,ref.mol.nao),np.nan))
        ref.mol.set_geom_('H 0 0 0; F 0 0 1.1')
        with self.assertRaisesRegex(ValueError,'changed'):
            calc.integrate([0]*3,np.eye(3),(2,2,2),dict())

    def test_bond_projection(self):
        coords = [[1.,2.,3.],[1.,5.,7.]]
        grad = [[0.,.3,.4],[0.,-.3,-.4]]
        self.assertAlmostEqual(bond_force(coords,grad,0,1),.5)
        self.assertAlmostEqual(bond_force(coords,grad,1,0),.5)
        with self.assertRaises(ValueError):
            bond_force(coords,grad,1,1)

    def test_hydrogen_spin_density_and_box_convergence(self):
        # One electron in a normalized primitive 1s. No fitting or solver.
        mol = gto.M(atom='H 0 0 0',basis={'H':[[0,[1.,1.]]]},spin=1,verbose=0)
        zero = np.empty((1,0))
        empty = occupied(mol,zero,charge=1,multiplicity=1)
        one = occupied(mol,[[1.]],zero,charge=0,multiplicity=2)
        calc = Densities(empty,{'atom':one})
        box = np.eye(3)*10
        args = ([(16,16,16),(24,24,24),(32,32,32)],{'atom':[0]})
        result = calc.convergence([-5.]*3,box,*args)
        self.assertTrue(result['lastGridPairPassed'])
        self.assertLess(result['maxBalanceError'],1e-12)
        self.assertEqual(result['physicalConvergence'],'unresolved')
        self.assertFalse(calc.convergence([0.]*3,box,*args)['lastGridPairPassed'])
        with self.assertRaises(ValueError):
            calc.convergence([0.]*3,box,[(20,20,20),(20,20,20)],{})


if __name__ == '__main__':
    unittest.main()
