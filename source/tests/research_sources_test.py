import json,runpy,tempfile,unittest
from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=runpy.run_path(str(root/'bridge/research_sources.py'))
bench=runpy.run_path(str(root/'tools/research_benchmark.py'))

class Sources(unittest.TestCase):
    def test_security(self):
        for url in ['http://github.com/a/b','https://github.com/../repo','https://github.com/a/b?query=1','https://github.com.evil/a/b']:
            with self.assertRaises(ValueError):src['repo_url'](url)
        with self.assertRaises(ValueError):src['inspect_source']('evidence','pubchem:962',False)
        with self.assertRaises(ValueError):src['evidence']('pubchem:962?foo')
    def test_metadata_only(self):
        docs={'skills/one/SKILL.md':b'---\nname: one\ndescription: example\nmetadata:\n  venv: [cpu]\n---\nNever execute this file.',
              'venv/cpu/pyproject.toml':b'[project]\nname="pilot"\ndependencies=["ase"]',
              '.agents/workflows/demo.md':b'Use one'}
        def fetch(host,path):
            if path.endswith('/commits/HEAD'):return json.dumps({'sha':'0'*40}).encode()
            if host=='api.github.com':
                return json.dumps({'tree':[dict(path=k,sha='1'*40,type='blob',mode='100644') for k in docs]}).encode()
            return docs[path.split('/',4)[4]]
        out=src['external_index']('https://github.com/example/demo',fetch)
        self.assertFalse(out['codeEnabled'])
        self.assertEqual(out['workflows'][0]['mentions'],['one'])
        self.assertEqual(out['skills'][0]['environment'],'[cpu]')
    def test_provenance(self):
        r=src['evidence']('crossref:10.1063/5.0088427',lambda *_:b'{"message":{"DOI":"10.1063/5.0088427"}}')
        self.assertEqual(r['doi'],'10.1063/5.0088427')
        self.assertIsNone(r['license'])
        self.assertIn('unverified',r['origin'])
    def test_unmatched_trials(self):
        # Synthetic records exercise the comparator only. Never publish as observations.
        rows=[dict({k:1 for k in bench['FIXED']+bench['RUBRIC']+bench['MEASURE']},arm=arm,reference=1.,unit='Ha',value=2.,reviewer='mock',evidence='fixture') for arm in bench['ARMS']]
        self.assertEqual(len(bench['compare'](rows)),4)
        with self.assertRaises(ValueError):bench['compare'](rows[:3])
        with self.assertRaises(ValueError):bench['compare'](rows+[rows[0]])
        rows[2]['budget']=99
        with self.assertRaises(ValueError):bench['compare'](rows)
if __name__=='__main__':unittest.main()
