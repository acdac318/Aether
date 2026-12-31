"""Numerical, phase, geometry and independent-table checks at one CPU thread."""
import os
for variable in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS",
                 "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from importlib.util import find_spec
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"bridge"))
import observation_pes as pes


def atom(el,x=0,y=0,z=0):
    return dict(el=el,x=x,y=y,z=z)


class ObservationPES(unittest.TestCase):
    def test_batch_lookup_preserves_scalar_order_and_validates_every_point(self):
        axes=[dict(kind="distance",values=[1.,2.]),dict(kind="angle",values=[90.,120.,150.])]
        points=[[2.,150.],[1.2,111.],[1.,90.],[1.2,111.]]
        x,y=np.meshgrid([1.,2.],[90.,120.,150.],indexing="ij")
        diagonal=x*y
        for key,representation,data in (
            ("energiesEV","adiabatic",np.stack((diagonal,diagonal+1),axis=-1)),
            ("potentialEV","diabatic",diagonal[...,None,None]*np.array([[1.,-.25],[-.25,2.]]))):
            table=dict(axes=axes,representation=representation,**{key:data.tolist()})
            with patch.object(pes,"_table_arrays",wraps=pes._table_arrays) as parse:
                result=pes.interpolate_many(table,points)
                parse.assert_called_once()
            self.assertEqual(result["representation"],representation)
            self.assertEqual(result[key],[pes.interpolate(table,p)[key] for p in points])
            diagonal_values=np.asarray(result[key])[...,0]
            if key=="potentialEV":
                diagonal_values=diagonal_values[:,0]
            np.testing.assert_allclose(diagonal_values,[a*b for a,b in points],rtol=2.e-15,atol=0.)
            for bad in ([], points[0], points+[[1.,151.]], [[np.nan,120.]], [[1.]], [[[1.,90.]]]):
                with self.assertRaises(ValueError):
                    pes.interpolate_many(table,bad)
            with self.assertRaises(ValueError):
                pes.interpolate(table,points)

    def test_signed_dihedral_and_fragment(self):
        atoms=[atom("H",0,1),atom("C"),atom("C",1.3),atom("H",1.3,1),atom("H",1.3,1,1)]
        axes=[dict(kind="dihedral",atoms=[1,2,3,4],move=[4,5],values=[-90,0,90])]
        for angle in (-90,90):
            xyz=pes.geometry(atoms,axes,[angle])
            np.testing.assert_allclose(xyz[3],[1.3,0,angle/90],atol=1e-13)
            self.assertAlmostEqual(np.linalg.norm(xyz[3]-xyz[4]),1)
        self.assertEqual(atoms[3]["y"],1)

    def test_conflicting_axes(self):
        a=dict(kind="distance",atoms=[1,2],values=[1,2])
        with self.assertRaisesRegex(ValueError,"axis conflict"):
            pes.geometry([atom("H"),atom("H",1)],[a,a],[1,2])
        with self.assertRaisesRegex(ValueError,"undefined"):
            pes.geometry([atom("H",1),atom("C"),atom("H",-1)],
                         [dict(kind="angle",atoms=[1,2,3],values=[90,120])],[110])

    def test_walk(self):
        path=list(pes._walk((3,4,3)))
        self.assertEqual(len(set(path)),36)
        self.assertTrue(np.all(np.sum(abs(np.diff(path,axis=0)),axis=1)==1))

    def test_real_sign_and_assignment(self):
        order,sign,good,diag=pes._track(np.array([[.02,-.99],[.98,.02]]),.5,.1)
        np.testing.assert_array_equal(order,[1,0])
        np.testing.assert_array_equal(sign,[-1,1])
        self.assertTrue(good.all())
        np.testing.assert_allclose(np.diag(diag["phaseAlignedOverlap"]),[.99,.98])
        _,_,good,_=pes._track(np.array([[1.,-1.],[1.,1.]])/np.sqrt(2),.2,.01)
        self.assertFalse(good.any())
        candidates=list(pes._minima(np.array([[1.,2.],[1.,1.02],[1.,2.]]),.001))
        self.assertEqual(candidates[0]["index"],[1])
        self.assertEqual(list(pes._minima(np.array([[1.,2.],[1.,1.],[1.,2.]]),.001)),[])

    def test_external_diabatic_and_bounds(self):
        data=dict(representation="diabatic",axes=[dict(kind="distance",unit="angstrom",values=[1,2])],
                  potentialEV=[[[1,.2],[.2,2]],[[2,.4],[.4,1]]])
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"independent.json"
            path.write_text(json.dumps(data))
            np.testing.assert_allclose(pes.interpolate(path,[1.5])["potentialEV"],[[1.5,.3],[.3,1.5]])
        for q in [[.999],[2.001],[np.nan]]:
            with self.assertRaises(ValueError):
                pes.interpolate(data,q)
        data["potentialEV"][0][0][1]=-.2
        with self.assertRaises(ValueError):
            pes.load_table(data)
        with self.assertRaises(ValueError):
            pes.load_table(dict(data,representation="adiabatic"))

    @unittest.skipUnless(find_spec("pyscf"),"PySCF needed for the real electronic calculation")
    def test_water_two_axes(self):
        result=pes.calculate(dict(atoms=[atom("O"),atom("H",.96),atom("H",-.24,.93)],
                                 axes=[dict(kind="distance",atoms=[1,3],values=[.95,.97]),
                                       dict(kind="angle",atoms=[2,1,3],values=[104,106])]))
        self.assertEqual(np.shape(result["energiesEV"]),(2,2,2))
        self.assertEqual([x["index"] for x in result["frames"]],[[0,0],[0,1],[1,1],[1,0]])
        self.assertTrue(result["trackingReliable"])
        self.assertIsNone(result["nonadiabaticCouplings"])
        interp=pes.interpolate(result,[.96,105])
        np.testing.assert_allclose(interp["energiesEV"],np.mean(result["energiesEV"],axis=(0,1)))
        self.assertNotIn("potentialEV",interp)
        json.dumps(result,allow_nan=False)

    @unittest.skipUnless(find_spec("pyscf"),"PySCF needed for the real electronic calculation")
    def test_adaptive_tracking_keeps_original_grid(self):
        q=dict(atoms=[atom("Li"),atom("H",z=1.6)],
               axes=[dict(kind="distance",atoms=[1,2],values=[1.45,1.85])],
               method="CASCI",activeElectrons=2,activeOrbitals=2,roots=2)
        coarse=pes.calculate(q)
        self.assertEqual(len(coarse["trackingPoints"]),0)
        # Tighten the threshold above the observed coarse overlap to require refinement.
        thresh=(1.+min(coarse["frames"][-1]["overlapSquared"]))/2
        with patch.object(pes,"_model",wraps=pes._model) as model:
            fine=pes.calculate(dict(q,maxTrackingPoints=3,minOverlapSquared=thresh),reuse_basis=True)
            model.assert_called_once()
        self.assertEqual(len(fine["frames"]),2)
        self.assertTrue(1<=len(fine["trackingPoints"])<=3)
        self.assertTrue(fine["trackingReliable"])
        np.testing.assert_allclose(fine["energiesEV"],coarse["energiesEV"],atol=1.e-9,rtol=0.)
        self.assertEqual(len(fine["trackingPoints"]),len(fine["refinedLinks"]))
        self.assertIsNot(fine["frames"][0]["resources"], fine["frames"][1]["resources"])
        self.assertIsNot(fine["frames"][0]["initialActiveMOs"], fine["frames"][1]["initialActiveMOs"])

    @unittest.skipUnless(find_spec("pyscf"),"PySCF needed for the real electronic calculation")
    def test_lih_core_and_multistate(self):
        from pyscf import lib
        job=dict(atoms=[atom("Li"),atom("H",z=1.6)],
                 axes=[dict(kind="distance",atoms=[1,2],values=[1.55,1.60,1.65])])
        for method in ("CASCI","SA-CASSCF"):
            result=pes.calculate(dict(job,method=method))
            self.assertTrue(result["trackingReliable"])
            self.assertTrue(all(f["converged"] for f in result["frames"]))
            self.assertTrue(np.all(np.diff(result["energiesEV"],axis=-1)>0))
            with lib.with_omp_threads(1):
                state,_,_=pes._solve(result["settings"],np.array([[0,0,0],[0,0,1.6]]))
            # A change in sign of the doubly occupied core changes both
            # determinant signs. The many-electron overlap must be unchanged.
            reflected=state["coeff"].copy()
            reflected[:,0]*=-1
            np.testing.assert_allclose(pes._overlap(state,dict(state,coeff=reflected)),np.eye(2),atol=1e-8)
            # Removing the common core makes every full determinant overlap zero.
            reflected[:,0]=0
            np.testing.assert_allclose(pes._overlap(state,dict(state,coeff=reflected)),0.,atol=1e-12)

    def test_mirror(self):
        source=ROOT/"bridge/observation_pes.py"
        mirror=ROOT/"python/src/aether_research"/source.name
        if mirror.is_file():
            self.assertEqual(source.read_bytes(),mirror.read_bytes())
        else:
            config=(ROOT.parent/"pyproject.toml").read_text(encoding="utf-8")
            self.assertIn('aether_research = "source/bridge"',config)
            self.assertTrue(source.is_file())


if __name__=="__main__":
    unittest.main()
