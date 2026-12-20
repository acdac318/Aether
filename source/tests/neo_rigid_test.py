"""Exercise moving-centre integrals independently of SCF convergence."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, scf

root = Path(__file__).resolve().parents[1]
if (root / "python/src/aether_research").is_dir():
    sys.path.insert(0, str(root / "python/src"))

import aether_research as ae
from aether_research.multicomponent import ScanIntegrals, _pack_rhf


def water(x):
    return [dict(el="H",x=x,y=0,z=.58), dict(el="O",x=0,y=0,z=0),
            dict(el="H",x=-.76,y=0,z=.58)]


class MovingAtomTest(unittest.TestCase):
    def test_native_rhf_full_and_tail(self):
        rng = np.random.default_rng(116)
        n = 24
        p = n*(n+1)//2
        for start in (0, 17):
            ref = rng.normal(size=p*(p+1)//2)
            actual = ref.copy()
            with patch.dict("os.environ",{"AETHER_RUST":"off"}):
                _pack_rhf(ref,n,first_ao=start)
            if _pack_rhf(actual,n,first_ao=start).packing_backend != "rust":
                self.skipTest("No native s8 transform available")
            np.testing.assert_array_equal(actual,ref)

    def test_partial_s8_and_jk_against_full_s8(self):
        # Non-planar, two moving atoms, combined s,p,d shells.
        def mol(x):
            return gto.M(atom=[("O", (0,0,0)),("H",(0,0,1.)),("C",(x,.14,-1.3)),("H",(-.2,x,-2.))],
                         basis="cc-pvdz",verbose=0)
        first = mol(.1)
        buf = ScanIntegrals(first, 2)
        rng = np.random.default_rng(116)
        for k, shift in enumerate((.1,.14,.08)):
            m = mol(shift)
            stats = buf.update(m)
            self.assertEqual(stats["total"],stats["reused"]+stats["updated"])
            self.assertEqual(stats["reused"]>0,k>0)
            full = m.intor("int2e",aosym="s8")
            np.testing.assert_allclose(buf.eri,full,atol=2e-13,rtol=0.)
            d = rng.normal(size=(m.nao,m.nao))
            d += d.T
            j, exchange = scf.hf.dot_eri_dm(full,d,hermi=1)
            np.testing.assert_allclose(buf.operator(m,d),j-.5*exchange,atol=2e-12,rtol=0.)
        moved = mol(.13)
        xyz = moved.atom_coords()
        xyz[0,0] += 1.e-12
        moved.set_geom_(xyz,unit="Bohr")
        with self.assertRaisesRegex(ValueError,"fixed centres"):
            buf.update(moved)

    def test_reorder_and_recompute(self):
        frames = [water(.76),water(.79)]
        for energy in (True,False):
            kw = dict(sites=[1],basis="cc-pvdz",energy_only=energy)
            full = ae.neo_scan(frames,**kw,reuse=False)
            scan = ae.neo_scan(frames,**kw,**({"predictor":"relaxed"} if energy else {}))
            self.assertGreater(scan["points"][1]["integrals"]["reused"],0)
            for i, (row, ref) in enumerate(zip(scan["points"],full["points"])):
                self.assertEqual(row["sites"],[1])
                self.assertEqual([a["el"] for a in row["atoms"]],["H","O","H"])
                self.assertAlmostEqual(row["atoms"][0]["x"],frames[i][0]["x"])
                self.assertAlmostEqual(row["neo"]["deltaEnergyHa"],ref["neo"]["deltaEnergyHa"],delta=2e-10)
                for sym in ("H","D"):
                    val, wanted = row["neo"][sym], ref["neo"][sym]
                    self.assertAlmostEqual(val["energyHa"],wanted["energyHa"],delta=2e-10)
                    if energy:
                        self.assertEqual(val["predictor"],"relaxed")
                        self.assertLess(val["jointResidual"],1.e-8)
                        if i==1:
                            self.assertGreater(val["inheritedPairs"],0)
                    else:
                        p = val["nuclei"][0]
                        self.assertEqual(p["atom"],1)
                        self.assertAlmostEqual(p["rmsA"],wanted["nuclei"][0]["rmsA"],delta=2e-8)

    def test_no_history_for_large_jump(self):
        rows = ae.neo_scan([water(.76),water(1.05)],[1],basis="cc-pvdz",energy_only=True,
                           predictor="relaxed")["points"]
        self.assertFalse(rows[-1]["projectedInitialGuess"])
        self.assertEqual(rows[-1]["neo"]["H"]["inheritedPairs"],0)
        self.assertGreater(rows[-1]["integrals"]["reused"],0)

    def test_disabled_and_invalid_switches(self):
        frames = [water(.76), water(.80)]
        for kw in (dict(integral_reuse=0),dict(predictor="unknown"),dict(predictor="joint")):
            with self.assertRaises(ValueError):
                ae.neo_scan(frames,[1],**kw)
        with self.assertRaises(ValueError):
            ae.neo_scan(frames,[1,3],energy_only=True,predictor="relaxed")
        rows=ae.neo_scan(frames,[1],basis="cc-pvdz",integral_reuse=False,energy_only=True)["points"]
        self.assertFalse(any("integrals" in row for row in rows))


if __name__ == "__main__":
    unittest.main()
