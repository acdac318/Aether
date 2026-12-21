"""Offline adapter guardrails. Optional integration checks use an operator-supplied reviewed bundle."""
import json,os,runpy,sys,tempfile,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
root=Path(__file__).resolve().parents[1]
def load(name):return runpy.run_path(str(root/name))
eng=load('bridge/local_engines.py')
ext=load('bridge/isolated_skills.py')
install=load('tools/reviewed_skills.py')
q=json.loads((root/'examples/voltage.json').read_bytes())
s=json.loads((root/'examples/crosscheck-water.json').read_bytes())
water={k:v for k,v in s.items() if k not in ('engines','toleranceHa')}
class Checks(unittest.TestCase):
    def test_deck(self):
        for kind in ('orca','psi4'):
            a=dict(water,kind=kind)
            self.assertIn('0 1\nO ',eng['deck'](a))
            for change in [dict(cores=0),dict(method='raw'),dict(multiplicity=2),dict(basis='sto-3g\n! X'),dict(command='someprogram'),dict(atoms=[a['atoms'][0]]*2)]:
                with self.assertRaises(ValueError):eng['deck']({**a,**change})
    def test_orca(self):
        line='Program Version 6.1.1\nSCF CONVERGED AFTER 10\nFINAL SINGLE POINT ENERGY -75.2\nORCA TERMINATED NORMALLY'
        self.assertEqual(eng['parse_orca'](line,water)['energyHa'],-75.2)
        for text in [line[:-1],line+line,line+'\nSCF NOT CONVERGED']:
            with self.assertRaises(ValueError):eng['parse_orca'](text,water)
    def test_claims(self):
        record=dict(status='complete',result={'frequenciesCm':[0,5039.89]},input={'atoms':[{},{}]},metrics={'energyHa':-1.1})
        for spec in [dict(goal='振動数',action='energy'),dict(goal='全エネルギー',unit='eV'),dict(goal='frontier orbital gap'),dict(goal='total energy difference'),dict(goal='experimental wavenumber'),dict(goal='全エネルギー',unit='Ha',value=1)]:
            self.assertEqual(eng['observable'](record,spec)['status'],'withheld')
        self.assertEqual(eng['observable'](record,dict(goal='H2 stretching wavenumber'))['value'],5039.89)
    def test_policy(self):
        for field in [dict(source=''),dict(skill='other'),dict(input={**q['input'],'n_metal':0}),dict(input={**q['input'],'e_full':float('inf')})]:
            with self.assertRaises(ValueError):ext['validate']({**q,**field})
        for url in ['https://other.org','https://github.com/learningmatter-mit/AtomisticSkills/tree/main']:
            with self.assertRaises(ValueError):install['stage'](url,root)
    def test_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'test.zip'
            with zipfile.ZipFile(p,'w') as z:
                z.comment=ext['PIN'].encode()
                for name in install['entries']:z.writestr(name,b'changed')
            with self.assertRaises(ValueError):install['inspect'](p)
            with patch.dict(os.environ,AETHER_SKILL_ARCHIVE=str(p)):
                with self.assertRaisesRegex(ValueError,'hash mismatch'):ext['calculate'](q)
    def test_scorer(self):
        parse=load('tools/score_local_trials.py')['parse']
        self.assertEqual(parse('{"value":1,"value":2}'),{})
        self.assertEqual(parse('unscored comment {"value":1}'),{})
        self.assertEqual(parse('{"value":0} [end of text]'),{'value':0})
    @unittest.skipUnless(os.getenv('AETHER_SKILL_ARCHIVE'),'requires a reviewed archive')
    def test_sandbox(self):
        x=ext['calculate'](q)
        self.assertAlmostEqual(x['voltageV'],3.260441522078377,places=10)
        self.assertEqual(x['commit'],ext['PIN'])
    @unittest.skipUnless(sys.platform=='linux' and os.getenv('AETHER_SKILL_ARCHIVE'),'requires Linux test host')
    def test_boundaries(self):
        fn=ext['sandbox']
        data=fn(dict(skill='probe',input={},source="""
def probe():
 import os,socket
 out={}
 for k,fn in [('files',lambda:open('/etc/passwd')),('home',lambda:open('/home')),('network',lambda:socket.socket()),('write',lambda:open('/temp-file','w')),('fork',os.fork)]:
  try:fn()
  except OSError:out[k]=True
  else:out[k]=False
 out['env']='AETHER_SKILL_ARCHIVE' not in os.environ
 return out
"""))
        self.assertTrue(all(data.values()),data)
if __name__=='__main__':unittest.main()
