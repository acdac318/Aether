"""Audit the archived run, then compare the current solver with the same Psi4 data."""
import copy
import json
from pathlib import Path
import runpy
import unittest

ROOT=Path(__file__).resolve().parents[1]
history = ROOT / 'history' / 'molecular-crosscheck'
api=runpy.run_path(str(history/'tools/molecular_crosscheck.py'))
report=json.loads((ROOT.parent/'docs/molecular-crosscheck.json').read_text(encoding='utf-8'))


def case(name):
    return copy.deepcopy(next(r for r in report['cases'] if r['id']==name))


def compare(row):
    return api['compare'](row['input'],row['aether'],row['psi4'])


class Audit(unittest.TestCase):
    def test_numeric_record(self):
        result=api['audit'](report)
        self.assertTrue(report['catalogComplete'])
        self.assertEqual(result['failed'],0)
        self.assertEqual(result['agree'],16)
        self.assertEqual(result['incomparable'],1)
        self.assertLess(result['maximumAbsoluteDifferences']['gradientHaBohr'],2e-6)

    def test_current_solver_against_archived_psi4(self):
        current = runpy.run_path(str(ROOT / 'tools' / 'molecular_crosscheck.py'))
        self.assertEqual(api['LIMIT'], current['LIMIT'])
        self.assertEqual(api['catalog'](), current['catalog']())
        calculate = current['aether_worker']()
        for row in report['cases']:
            with self.subTest(case=row['id']):
                job = current['catalog']()[row['id']]
                value = calculate(job)
                result = current['compare'](job, value, row['psi4'])
                self.assertEqual(result['status'], row['comparison']['status'], result)
                if result['status'] == 'incomparable':
                    self.assertEqual(row['id'], 'lithium-fluoride-default-rhf')
                    self.assertEqual(result['radialDifferences'], ['1:2'])

    def test_basis_mismatch_is_not_an_engine_failure(self):
        raw=case('lithium-fluoride-default-rhf')
        matched=case('lithium-fluoride-rhf')
        self.assertEqual(raw['aether']['nao'],raw['psi4']['nao'])
        self.assertEqual(raw['aether']['basis'],raw['psi4']['basis'])
        self.assertEqual(compare(raw)['status'],'incomparable')
        self.assertEqual(compare(raw)['radialDifferences'],['1:2'])
        self.assertGreater(compare(raw)['errors']['energyHa'],4e-4)
        self.assertEqual(compare(matched)['status'],'agree')
        self.assertLess(compare(matched)['errors']['energyHa'],1e-8)
        matched['psi4']['radial']['1:0']='altered'
        self.assertEqual(compare(matched)['status'],'failed')

    def test_condition_and_atom_order_mismatch(self):
        for key,value in [('charge',1),('multiplicity',3),('alpha',2),('spherical',False),('threads',2),
                          ('basis','def2-svp'),('frozenCore',1),('densityFitting',True),
                          ('scfType','DF'),('mp2Type','DF'),('derivative','numeric')]:
            with self.subTest(key=key):
                row=case('water-mp2')
                row['psi4'][key]=value
                self.assertEqual(compare(row)['status'],'failed')
        row=case('water-rhf')
        row['psi4']['geometryBohr'].reverse()
        self.assertIn('geometryBohr',compare(row)['flags'])

    def test_gradient_and_finite_difference(self):
        row=case('water-mp2')
        row['aether']['finiteDifference']['plusHa']+=1e-5
        self.assertIn('MP2 finite difference',compare(row)['flags'])
        row=case('water-rhf')
        row['psi4']['gradientHaBohr'][1][0]+=1e-3
        self.assertIn('translationHaBohr',compare(row)['flags'])
        self.assertEqual(compare(row)['maxGradientComponent'],dict(atom=2,axis='x'))
        row['aether']['gradientHaBohr'].pop()
        with self.assertRaises(ValueError):
            compare(row)

    def test_matching_unstable_scf_remains_flagged(self):
        row=case('stretched-nitrogen-rhf')
        self.assertEqual(compare(row)['status'],'agree')
        self.assertIn('unstable',compare(row)['review'])

    def test_mp2_response_residuals_and_original_warnings(self):
        examples=[r for r in report['cases'] if r['input']['method']=='MP2']
        self.assertEqual(len(examples),5)
        for item in examples:
            row=copy.deepcopy(item)
            data=row['aether']['response']
            self.assertTrue(any('Krylov' in s for s in row['aether']['diagnostics']))
            self.assertIn('Aether diagnostics',compare(row)['review'])
            self.assertGreater(data['stockResidual'],1.e-9)
            self.assertLess(data['residual'],1.e-11)
            self.assertLess(data['changeHaBohr'],api['LIMIT']['gradientHaBohr'])
            data['residual']=1.e-6
            self.assertIn('responseResidual',compare(row)['flags'])
            data['stockGradientHaBohr'][0][0]+=.01
            self.assertIn('MP2 response audit',compare(row)['flags'])

    def test_missing_or_changed_results(self):
        row=case('water-rhf')
        row['aether']=dict(error='interrupted')
        self.assertEqual(compare(row)['status'],'failed')
        for change in ('nonfinite','energy','limits','source','coverage'):
            data=copy.deepcopy(report)
            if change=='nonfinite':
                data['cases'][0]['psi4']['energyHa']=float('nan')
            elif change=='energy':
                data['cases'][0]['aether']['energyHa']+=.01
            elif change=='limits':
                data['limits']['energyHa']=.1
            elif change=='source':
                data['sourceSHA256'].clear()
            else:
                data['cases'].pop()
            with self.subTest(change=change), self.assertRaises(ValueError):
                api['audit'](data)


if __name__=='__main__':
    unittest.main()
