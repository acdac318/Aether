from pathlib import Path
import json,runpy,unittest,tempfile,copy
ROOT=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(ROOT/'bridge/study_api.py'))
Study=api['Study']
class Workflows(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.study=Study('pair',tmp.name)
        self.plan=json.loads((ROOT/'examples/research-pair.json').read_bytes())
    def test_handoff(self):
        s=self.study
        preview=s.workflow(self.plan)
        self.assertEqual(list(s.monitor()),[])
        a=s.workflow(self.plan,max_new=1)
        self.assertEqual(a['state'],'paused',a)
        self.assertEqual(a['remaining'],['D'])
        b=Study(s.title,s.path.parent).workflow({'resume':a['workflow']},max_new=1)
        self.assertEqual(b['state'],'complete',b)
        self.assertEqual(len(list(s.monitor())),2)
        self.assertTrue(b['results']['H']['reused'])
        self.assertGreater(b['results']['H']['metrics']['energyHa'],b['results']['D']['metrics']['energyHa'])
        self.assertEqual(b['physicalConvergence'],'unresolved')
        self.assertEqual(b['comparison']['status'],'matched-inputs')
        self.assertAlmostEqual(b['comparison']['value'],-0.01180997684478,places=8)
        self.assertEqual(b['comparison']['sources']['H']['digest'],a['results']['H']['digest'])
        steps=preview['jobs']
        steps[1]['input']['basis']='6-31g'
        self.assertEqual(api['module']('research_skills')['isotope_pair'](steps,b['results'])['status'],'incomparable')
        self.assertEqual(s.validate()['complete'],2)
    def test_evidence(self):
        job=self.study.run(Study.skills(key='rhf')['example'])
        q=dict(id=job['id'],metric='energyHa',value=job['metrics']['energyHa']*27.211386245981,
               unit='eV',origin='external-calculation',locator='fixture',sourceSHA256='0'*64,version='test-only',
               observable='RHF total energy',tolerance=1.e-8,conditions=job['input'])
        self.assertTrue(self.study.reference(q)['withinTolerance'])
        for change in [dict(unit='K'),dict(conditions={**job['input'],'temperature':200}),dict(origin='estimate')]:
            self.assertEqual(self.study.reference({**q,**change})['status'],'withheld')
        with self.assertRaises(ValueError):self.study.reference({**q,'origin':'measurement'})
    def test_rejection(self):
        for change in [{'multiplicity':2},{'command':'bad'},{'kind':'bands'}]:
            bad=copy.deepcopy(self.plan)
            bad['steps'][0]['input'].update(change)
            with self.assertRaises(ValueError):self.study.workflow(bad,max_new=2)
        self.plan['steps'][0]['after']=['D']
        with self.assertRaises(ValueError):self.study.workflow(self.plan)
        self.assertEqual(list(self.study.monitor()),[])
    def test_discovery(self):
        for k in Study.skills(limit=200):
            x=Study.skills(key=k['id'])
            self.assertTrue((ROOT.parent/x['reference']).is_file(),x)
            self.assertIn('kind',x['example'])
        self.assertEqual(self.study.workflow({'goal':'重水素置換による半導体の変化'})['route'],'isotope-screen')
        self.assertEqual(self.study.workflow({'goal':'Compare CO2 adsorption in MOFs'})['state'],'needs-input')
        self.assertFalse(Study.skills('xyzzy'))
if __name__=='__main__':unittest.main()
