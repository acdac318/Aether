"""Exercise every research MCP tool across a real process handoff."""
from pathlib import Path
import sqlite3, json, runpy, subprocess, sys, tempfile, unittest, os

ROOT=Path(__file__).resolve().parents[1]
api=runpy.run_path(str(ROOT/'bridge/study_api.py'))
sample=dict(kind='pyscf',method='rhf',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0.,.74)])


class StudyLedger(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.label='水素 / reproducibility'
        self.called=set()

    def connect(self):
        self.p=subprocess.Popen([sys.executable,'-I','-B',str(ROOT/'bridge/study_mcp.py'),'--root',str(self.root)],
                     stdin=subprocess.PIPE,stdout=subprocess.PIPE)
        self.addCleanup(self.close,self.p)
        self.rpc('initialize',dict(protocolVersion='2025-06-18'))
        self.advertised={t['name'] for t in self.rpc('tools/list',{})['tools']}

    def close(self,p):
        p.stdin.close()
        self.assertEqual(p.wait(timeout=20),0)
        p.stdout.close()

    def rpc(self,m,params):
        self.p.stdin.write((json.dumps(dict(jsonrpc='2.0',id=1,method=m,params=params))+'\n').encode())
        self.p.stdin.flush()
        return json.loads(self.p.stdout.readline())['result']

    def call(self,op,**args):
        if op not in ('capabilities','crystal','studies','skills'):args['study']=self.label
        self.called.add('aether_'+op)
        r=self.rpc('tools/call',dict(name='aether_'+op,arguments=args))
        self.assertFalse(r.get('isError'),r)
        return json.loads(r['content'][0]['text'])

    def test_resume_and_audit(self):
        self.connect()
        self.assertIn('dmrg',self.call('capabilities')['materials'])
        self.assertFalse(self.call('budget')['configured'])
        screened=self.call('preflight',requests=[sample,dict(sample,multiplicity=0)])
        self.assertEqual([s['status'] for s in screened],['screened','invalid'])
        preview=self.call('crosscheck',spec=dict(engines=['pyscf','orca'],atoms=sample['atoms'],basis='sto-3g',charge=0,multiplicity=1,method='rhf',toleranceHa=1.e-8))
        self.assertEqual(preview['state'],'preview')
        route=self.call('solve',spec=dict(goal='全エネルギー',proposal='orbitals',job=dict(kind='pyscf',atoms=sample['atoms'],basis='sto-3g',charge=0,multiplicity=1)))
        self.assertEqual((route['state'],route['action'],route['corrected']),('preview','energy',True))
        self.assertFalse(route['methodFacts']['geometryOptimization'])
        for name in ('pulse','spectrum','splitting'):
            spec=json.loads((ROOT/'examples'/('hd-'+name+'.json')).read_bytes())
            preview=self.call('solve',spec=spec)
            self.assertEqual((preview['state'],preview['action']),('preview',name))
        self.assertEqual(self.call('skills',id='neo-hf')['example']['kind'],'NEO-HF')
        self.assertEqual(self.call('workflow',spec={'goal':'Ice Ic and Ice Ih'})['route'],'ice')
        ice=self.call('crystal',name='Ice Ic')
        self.assertEqual(len(ice['atoms']),24)
        self.call('plan',requests=[sample],text='Compare two bases')
        self.call('note',text='Continue after checkpoint')
        first=self.call('sweep',spec=sample,axes={'basis':['sto-3g','6-31g']},maxNew=1)
        self.assertEqual([r['status'] for r in first],['complete','pending'])
        self.close(self.p)
        self.connect()
        self.assertEqual(self.call('studies')[0]['study'],self.label)
        self.assertIn('Continue after checkpoint',str(self.call('monitor')['events']))
        self.assertEqual(len(self.call('resume')),2)
        row=self.call('run',spec=dict(sample,basis='sto-3g'))
        self.assertEqual(row['id'],first[0]['id'])
        observed=self.call('observable',id=row['id'],spec={'goal':'RHF total energy','unit':'Ha'})
        self.assertEqual(observed['value'],row['metrics']['energyHa'])
        self.assertEqual(self.call('observable',id=row['id'],spec={'goal':'振動数','action':'energy'})['status'],'withheld')
        with self.assertRaisesRegex(AssertionError,'completed ORCA job'):
            self.call('reparse',id=row['id'],maxNew=1)
        withheld=self.call('reference',spec=dict(id=row['id'],metric='energyHa',unit='Ha',observable='energy',origin='hypothesis',locator='test',value=-1.))
        self.assertEqual(withheld['status'],'withheld')
        self.assertNotIn('residual',withheld)
        self.assertEqual(self.call('record',id=row['id'])['input']['basis'],'sto-3g')
        self.assertGreater(self.call('estimate',requests=[dict(sample,basis='sto-3g')])[0]['wallSeconds'],0)
        query=dict(metric='energyHa',tolerance=1.e-6)
        c=self.call('converge',spec=dict(sample,basis='sto-3g'),axes={'basis':['6-31g']},**query)
        self.assertFalse(c['sampledControlsPass'])
        self.assertEqual(self.call('validate',scan=['basis'],**query)['convergence'][0]['status'],'refine')
        self.assertGreater(self.call('compare',metric='energyHa')['spread'],.001)
        self.assertIn('<svg',Path(self.call('figure',metric='energyHa')['path']).read_text())
        fail=self.call('run',spec=dict(sample,unknown=True))
        self.assertEqual(fail['status'],'failed')
        with self.assertRaisesRegex(AssertionError,'Only ordinary CPU'):
            self.call('recover_scf',id=fail['id'])
        bad=self.call('run',spec=dict(sample,multiplicity=0))
        self.assertEqual(self.call('recover',id=bad['id'],changes={'multiplicity':1})['status'],'complete')
        self.assertEqual(self.call('record',id=bad['id'])['status'],'failed')
        p=self.call('manuscript',**query)
        self.assertTrue(self.call('audit')['ok'])
        self.assertIn('PySCF',self.call('cite')['bibtex'])
        Path(p['manuscript']).write_text('Edited manually')
        self.assertFalse(self.call('audit')['ok'])
        q=self.call('supporting_info',**query)
        self.assertTrue((Path(q['directory'])/'supporting_information.pdf').read_bytes().startswith(b'%PDF'))
        self.assertNotEqual(p['directory'],q['directory'])
        self.assertEqual(self.call('reproduce',ids=[row['id']])[0]['differences']['energyHa'],0)
        self.assertFalse(self.call('audit')['ok'])
        report=self.call('timing',trace=True)
        self.assertGreater(report['workerCpuSamples'],0)
        self.assertGreaterEqual(report['failed'],2)
        self.assertTrue(report['traceEvents'])
        pair=self.call('compare_isotopes',spec=dict(method='NEO-HF',basis='sto-3g',sites=[2],molecule=sample['atoms']),maxNew=1)
        self.assertEqual(pair['state'],'complete',pair)
        self.assertEqual(pair['sign'],'D-H')
        with self.assertRaisesRegex(AssertionError,'No file paths'):
            self.call('compare_isotopes',spec=dict(method='NEO-HF',basis='sto-3g',sites=[2],molecule='any.xyz'))
        self.assertEqual(self.advertised,self.called)

    def test_modified_metric(self):
        s=api['Study'](self.label,self.root)
        d=s.run(sample)
        self.assertEqual(d['status'],'complete',d['error'])
        d['metrics']['energyHa']=0
        with s.db() as c:c.execute("UPDATE jobs SET data=?",(json.dumps(d),))
        with self.assertRaises(ValueError):s.validate()

    def test_ice_plan(self):
        s=api['Study']('Ice',self.root)
        ice=api['crystal']('Ice Ic',repeat=(2,2,2))
        t=s.sweep(structure=ice,method='Periodic-NEO',isotopes=['H','D'],
                  basis=['GTH-SZV','GTH-DZVP'],kmesh=[1,2,3,4],convergence=1.e-8,plan_only=True)
        self.assertEqual(len(t.ids),8)
        self.assertEqual(s.estimate([t.records[0]['input']])[0]['quantumNuclei'],128)
        self.assertTrue(all(c['status']=='incomplete' for c in t.validate()['convergence']))
        q=s.converge(t.records[0]['input'],{'bands.repeat':[[1]*3],'bands.mesh':[[2]*3]},metric='deltaGapMeV',tolerance=1)
        self.assertFalse(q['sampledControlsPass'])
        self.assertEqual(len(q['ids']),3)


if __name__=='__main__':unittest.main()
