"""Response checks against TDHF oscillator strengths and independent finite differences."""
import json
import math
import runpy
import subprocess
import sys
import unittest
from pathlib import Path

P=Path(__file__).resolve().parents[1]/"bridge"/"response.py"
DRIVER=runpy.run_path(str(P))
H2=[dict(el="H",x=0,y=0,z=0),dict(el="H",x=0,y=0,z=.74)]
WATER=[dict(el="O",x=0,y=0,z=0),dict(el="H",x=0,y=.75695,z=.58588),dict(el="H",x=0,y=-.75695,z=.58588)]


def calculate(atoms=H2,**opts):
    r=DRIVER["run"]({"atoms":atoms,"basis":"sto-3g",**opts})
    json.dumps(r,allow_nan=False)
    return r


class FrequencyResponse(unittest.TestCase):
    def test_dynamic_sum_rule(self):
        # H2 in STO-3G has exactly one singlet particle-hole pair.
        r=calculate(raman=False,wavelengthsNM=[532.,1064.])
        from pyscf import gto,scf
        m=gto.M(atom="H 0 0 0; H 0 0 .74",basis="sto-3g",verbose=0)
        td=scf.RHF(m).run().TDHF().run(nstates=1)
        f=td.oscillator_strength()[0]
        self.assertLess(r["alphaRelativeMismatch"],1e-5)
        self.assertAlmostEqual(r["isotropicAU"],f/td.e[0]**2,places=5)
        for d in r["dynamic"]:
            self.assertAlmostEqual(d["isotropicAU"],f/(td.e[0]**2-d["photonHa"]**2),places=6)
        self.assertLess(max(abs(t) for p in r["betaAU"] for q in p for t in q),1.e-3)

    def test_raman_stretch(self):
        r=calculate()
        line=r["lines"][0]
        self.assertAlmostEqual(line["relative"],100.)
        self.assertAlmostEqual(line["frequency"],5039.8945,delta=.1)
        # Separate bond stretch and finite *electric-field* polarizabilities. Only zz survives.
        def az(z):
            return calculate([H2[0],{**H2[1],"z":z}],raman=False)["alphaAU"][2][2]
        dadr=(az(.741)-az(.739))/.002
        dadq=dadr*math.sqrt(2/r["masses"][0])*.529177210903**3
        self.assertAlmostEqual(line["activityA4perU"],12*dadq**2,delta=.02)

    def test_hyperpolarizability(self):
        a=calculate(WATER,basis="6-31g**")
        b=calculate(WATER,basis="6-31g**",field=.0005,raman=False)
        self.assertAlmostEqual(a["betaAU"][2][2][2],b["betaAU"][2][2][2],delta=.005)
        self.assertLess(a["betaPermutationMismatchAU"],.005)
        self.assertEqual(len(a["lines"]),3)
        self.assertAlmostEqual(a["lines"][1]["activityA4perU"],78.6407,delta=.02)
        self.assertGreater(len(a["warnings"]),0)
        self.assertEqual(a["scfCalls"],25)

    def test_rejections(self):
        for opts in (dict(field=.1),dict(cores=True),dict(temperature=-1),dict(wavelengthsNM=[0]),
                     dict(basis="./mybasis"),dict(plugin="exec"),dict(verbosity=1),dict(multiplicity=3)):
            with self.assertRaises(ValueError):
                calculate(**opts)
        with self.assertRaisesRegex(ValueError,"pole"):
            calculate(WATER,raman=False,wavelengthsNM=[100.],basis="6-31g**")

    def test_cli(self):
        p=subprocess.run([sys.executable,"-I","-X","utf8","-B",str(P)],capture_output=True,
                         input=json.dumps(dict(atoms=H2,basis="sto-3g")).encode(),timeout=90)
        self.assertEqual(p.returncode,0,p.stderr.decode(errors="replace"))
        result=json.loads(p.stdout)
        self.assertEqual(result["format"],"aether.response.result.v1")
        self.assertEqual(result["scfCalls"],21)


if __name__=="__main__":
    unittest.main(verbosity=2)
