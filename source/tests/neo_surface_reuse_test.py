"""Local PB4-D reuse cannot cross species, changed centres or scan boundaries."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib

root = Path(__file__).resolve().parents[1]
iso = runpy.run_path(str(root/"bridge/isotope_pcet.py"))
neo = iso["_engine"]("multicomponent")


class ScanReuse(unittest.TestCase):
    def test_pair_fields_keep_energy_order(self):
        rng = np.random.default_rng(327)
        ps = [dict(h=rng.normal(size=(3,3)),eri=rng.normal(size=(5,5,3,3))) for _ in range(3)]
        de = rng.normal(size=(5,5))
        dp = [rng.normal(size=(3,3)) for _ in ps]
        pairs = {key:rng.normal(size=(3,)*4) for key in ((0,2),(0,1),(1,2))}
        original = neo["_nuclear_fields"](ps,pairs,de,dp)
        energies = [np.sum(neo["left"](a,dp[j])*dp[i]) for (i,j),a in pairs.items()]
        terms = []
        fields = neo["_nuclear_fields"](ps,pairs,de,dp,terms)
        np.testing.assert_array_equal(fields, original)
        np.testing.assert_array_equal(terms, energies)

    def test_fixed_and_moving_quantum_centres(self):
        def atom(el,x,y=0.):
            return dict(el=el,x=x,y=y,z=0.)
        def compare(frames,sites,expected):
            count = 0
            saved = neo["pair"]
            def track(a,b,*args):
                nonlocal count
                if a.natm==b.natm==1:
                    count += 1
                return saved(a,b,*args)
            def run(reuse):
                r = iso["neo_scan"](frames,sites,basis="sto-3g",memoryMB=768,
                                   workers=1,cores=1,energy_only=True,integral_reuse=reuse)
                self.assertTrue(all(p["solver"]=="joint-verified" for p in r["points"]))
                return [p["neo"] for p in r["points"]]
            with patch.dict(neo["energy_path"].__globals__,pair=track):
                result = run(True)
                self.assertEqual(count,expected)
                reference = run(False)
                self.assertEqual(count-expected,2*len(frames))
                self.assertEqual(result,reference)
        with patch.dict(os.environ,AETHER_JOINT_NEO="on",AETHER_PACKED_MIXED="on"), lib.with_omp_threads(1):
            compare([[atom("H",-.24,.93),atom("H",.96),atom("O",x)]
                     for x in (-.01,0.,.01)],[1,2],2)
            compare([[atom("O",0.),atom("H",-.24,.93),atom("H",x)]
                     for x in (.95,.96,.97)],[2,3],6)


if __name__ == "__main__":
    unittest.main()
