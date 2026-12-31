"""Offline parser and computational checks with generated Cartesian inputs."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from pyscf import lib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
from orca_accelerated import audit, calculate


def h2(route='RHF STO-3G EnGrad', blocks='', r=.74):
    return f'! {route}\n{blocks}\n* xyz 0 1\nH 0 0 0\nH 0 0 {r}\n*\n'


class OfflineCheck(unittest.TestCase):
    def test_hf_gradient_by_displacement(self):
        result = calculate(h2(),2)
        self.assertAlmostEqual(result['energyHa'],-1.1167593073964,places=10)
        self.assertTrue(result['scfConverged'])
        self.assertFalse(result['targetStateVerified'])
        g = np.array(result['gradientHaPerBohr'])
        np.testing.assert_allclose(g.sum(axis=0),0,atol=1e-13,rtol=0)
        h=1e-4
        e = [calculate(h2('HF STO-3G NoRI SP',r=.74+i*h))['energyHa'] for i in (-1,1)]
        self.assertAlmostEqual(g[1,2],(e[1]-e[0])*lib.param.BOHR/(2*h),delta=2e-8)
        self.assertAlmostEqual(g[1,2],.0276796007068,places=10)

    def test_element_and_atom_assignments(self):
        deck = h2(blocks='%basis NewGTO H "6-31G" end end')
        deck = deck.replace('H 0 0 0.74',
                            'H 0 0 0.74 NewGTO S 2 1 2.0 0.6 2 0.5 0.5 P 1 1 0.8 1.0 end')
        result = audit(deck,6)
        self.assertTrue(result['allowed'],result['blocked'])
        b = result['basis']
        self.assertEqual([i['nao'] for i in b['assignments']],[2,4])
        self.assertTrue(b['countMatches'])
        self.assertFalse(b['orcaNormalizationVerified'])
        other = audit(deck.replace('0.6','0.7'),6)['basis']
        self.assertNotEqual(b['normalizedShellSHA256'],other['normalizedShellSHA256'])
        with self.assertRaisesRegex(ValueError,'dimension'):
            calculate(deck,7)

    def test_libxc_registry_and_named_basis(self):
        d = """! UKS 6-31+G* NoRI VeryTightSCF DefGrid3 TRAH EnGrad
%method Method DFT Functional hyb_gga_xc_bhandh end
%basis NewGTO Na "def2-TZVPD" end end
%scf MaxIter 200 STABPerform true STABNRoots 3 end
* xyz 0 2
H 0 0 0
Na 0 0 1.2
C 1 2 3
F 2.2 0 0
*
"""
        result = audit(d)
        self.assertEqual(result['basis']['nao'],73)
        self.assertEqual(result['scf']['stabnroots'],3)
        self.assertEqual(result['xc']['hybridFraction'],.5)
        self.assertEqual(result['xc']['libxcComponents'],[[435,1.]])
        self.assertFalse(result['allowed'])
        self.assertNotIn('xyz',json.dumps(result))
        other = audit(d.replace('bhandh','bhandhlyp'))
        self.assertNotEqual(result['xc']['libxcComponents'],other['xc']['libxcComponents'])
        pbe = audit(h2('PBE0 ma-def2-TZVP RIJCOSX def2/J D3BJ'))
        self.assertTrue(pbe['basis']['auxiliaryRequested'])
        self.assertEqual(pbe['xc']['hybridFraction'],.25)
        self.assertFalse(pbe['allowed'])

    def test_unsupported_is_not_silently_dropped(self):
        for deck in (h2('HF 6-31G CPCM(Water)'),h2(blocks='%scf MaxIter 150 end'),
                     h2('RHF STO-3G MORead NoAutoStart','%moinp "seed.gbw"'),
                     h2('HF STO-3G TightOpt Freq'),h2('HF STO-3G NoRI DefGrid3'),
                     h2('UHF STO-3G'),h2('RHF STO-3G PAL2'),h2('HF STO-3G D3BJ'),
                     h2(blocks='%basis NewAuxJGTO H "def2/J" end end'),
                     h2(blocks='%cpcm smd true SMDsolvent "water" end')):
            with self.subTest(route=deck.splitlines()[0]):
                report = audit(deck)
                self.assertTrue(report['safeNative'],report['blocked'])
                self.assertFalse(report['allowed'])
                with self.assertRaises(ValueError):
                    calculate(deck)
        self.assertFalse(audit(h2('HF STO-3G $payload'))['safeNative'])

    def test_refuse_linear_dependence(self):
        deck = h2(blocks='%basis NewGTO H S 1 1 1.2 1 S 1 1 1.2 1 end end')
        report = audit(deck)
        self.assertLess(report['basis']['minOverlapEigenvalue'],1e-8)
        self.assertFalse(report['allowed'])
        with self.assertRaisesRegex(ValueError,'linear dependence'):
            calculate(deck)


if __name__=='__main__':
    unittest.main()
