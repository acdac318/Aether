"""Cross-check active and embedded NEO against limiting models."""
from pathlib import Path
import runpy
import json
import unittest

here=Path(__file__).resolve().parent
neo=runpy.run_path(str(here/'neo-extended.py'))
calculate,job=neo['calculate'],neo['job']


class NeoActive(unittest.TestCase):
    def test_all_active(self):
        spec=job([['Li',0,0,0],['H',0,0,1.6]],[2],basis='sto-3g',roots=1)
        full=calculate(dict(spec,kind='NEO-FCI'),True)
        cas=calculate(dict(spec,kind='NEO-CASCI',activeElectrons=4,activeOrbitals=6),True)
        self.assertAlmostEqual(cas['energyHa'],full['energyHa'],places=9)
        self.assertAlmostEqual(sum(cas['activeNaturalOccupations']),4,places=7)

    def test_frozen_core(self):
        spec=job([['O',0,0,0],['H',0,.75,.585],['H',0,-.75,.585]],[2],
                 basis='sto-3g',activeElectrons=2,activeOrbitals=2)
        frozen=calculate(dict(spec,kind='NEO-CASCI',roots=1),True)
        relaxed=calculate(dict(spec,kind='NEO-CASSCF'),True)
        self.assertLessEqual(relaxed['energyHa'],frozen['energyHa']+1e-8)
        self.assertAlmostEqual(sum(frozen['activeNaturalOccupations']),2,places=7)

    def test_local_response(self):
        local=runpy.run_path(str(here.parent/'bridge/local_neo.py'))['calculate']
        case=json.loads((here.parent/'examples/embedded-neo.json').read_text())
        response=local(case)['controls']
        for k,r in response.items():
            self.assertLess(r['polarizationResidual'],1.e-7)
        case['embedding']['sites'][0]['alphaBohr3']=0
        fixed=local(case)['controls']
        for k in ('H','D','clamped'):
            self.assertLess(response[k]['energyHa'],fixed[k]['energyHa'])
        case['embedding']['sites'][0]['positionA']=[0.,0.,0.]
        with self.assertRaises(ValueError):local(case)


if __name__=='__main__':unittest.main()
