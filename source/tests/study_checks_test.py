"""Control failures at Study boundaries without restarting live jobs or engines."""
import copy
import importlib.util
import math
from pathlib import Path
import runpy
import subprocess
import sys
import unittest

bridge = Path(__file__).resolve().parents[1]/'bridge'
guard = runpy.run_path(str(bridge/'study_checks.py'))
api = runpy.run_path(str(bridge/'study_api.py'))
h2 = dict(kind='pyscf',atoms=[dict(el='H',x=0,y=0,z=z) for z in (0.,.74)])
molecular = dict(energy=-1.1167, energyUnit='Ha', converged=True)
cell = dict(cell=[[6,0,0],[0,6,0],[0,0,6]], atoms=h2['atoms'], mesh=[1,1,1])
periodic = dict(kind='periodicNEO',bands=cell,sites=[1])
pair = dict(converged=True,H=dict(energyHa=-1.,gapEV=2.), D=dict(energyHa=-1.01,gapEV=2.01),
            deltaGapMeV=10.)
neo = dict(kind='NEO-HF',atoms=h2['atoms'],nuclei=[dict(atom=1,isotope='D')])
op = dict(kind='quantumObservation',engine='open',model=dict(hamiltonian=[[0.,0.],[0.,0.]],
          initial=dict(state=1),duration=2.,dt=.1,stride=2))
wave = dict(kind='quantumObservation',engine='wave',model=dict(
            axes=[dict(min=-5,max=5,points=64,mass=1)],states=1,potential=[[0.]],
            initial=dict(state=0,center=[0],sigma=[.3]),dt=.1,duration=1.,stride=3))


class StudyChecks(unittest.TestCase):
    def test_controller_does_not_import_solver(self):
        code = ("import json,runpy,sys; d=runpy.run_path(sys.argv[1]); "
                "list(map(d['preflight'],json.loads(sys.argv[2]))); "
                "assert not set(sys.modules).intersection(('numpy','scipy','pyscf'))")
        import json
        subprocess.run([sys.executable,'-I','-B','-c',code,str(bridge/'study_checks.py'),
                       json.dumps([h2,periodic,neo])],check=True,timeout=15)

    def test_input_unchanged(self):
        for job in (h2, periodic, neo, op, wave, dict(h2,method='mp2',task='opt'),
                    dict(h2,charge=1,multiplicity=2,method='uhf'),
                    dict(neo,kind='NEO-DFT',epc='none')):
            b = copy.deepcopy(job)
            guard['preflight'](job)
            self.assertEqual(job,b)
        self.assertNotIn('maxSeconds',guard['molecular_spec'](dict(h2,maxSeconds=30)))

    def test_static_errors_before_start(self):
        for bad in [dict(h2,multiplicity=2),dict(h2,charge=-1),dict(h2,basis='unavailable'),
                    dict(h2,pyscf={'ecp':'def2'}),dict(h2,pyscf={'masses':[2,1]}),
                    dict(h2,atoms=[h2['atoms'][0]]*2),dict(h2,units='bohr'),
                    dict(h2,cores=4,memoryMB=256),dict(h2,pyscf=dict(activeOrbitals=0)),
                    dict(neo,nuclei=[dict(atom=0,isotope='H')]),dict(neo,kind='NEO-DFT'),
                    dict(periodic,sites=[1,1]),dict(periodic,bands=dict(cell,mesh=[0,1,1])),
                    dict(periodic,bands=dict(cell,atoms=[h2['atoms'][0],dict(el='H',x=0,y=6,z=0)]))]:
            with self.subTest(job=bad), self.assertRaises(guard['PreflightError']) as caught:
                guard['preflight'](bad)
            self.assertEqual(guard['classify'](caught.exception),'input')

    def test_error_categories(self):
        for e,want in ((TimeoutError(),'budget'),(BrokenPipeError(),'retryable'),
                       (MemoryError(),'budget'),('Nonfinite gradient','numerical'),
                       ('Missing convergence','incomplete'),('outlier','unknown')):
            self.assertEqual(guard['classify'](e),want)

    def test_output_and_scope(self):
        for bad in (None,{},[],{'status':'ok'}, {'converged':True}, {'energyHa':-1.},
                    dict(molecular,converged=1),dict(molecular,energy=None),dict(molecular,energyUnit='eV'),
                    dict(molecular,energy=math.nan),dict(molecular,energies=[0.,math.inf]),
                    dict(molecular,spinSquare=True),dict(molecular,effectiveSCFTolerance=1e-5),
                    dict(molecular,electronicSettings=dict(basis='sto-3g',alpha=1,beta=0),electrons=1)):
            self.assertTrue(guard['rejection'](h2,bad),bad)
        for task in ('freq','opt','optfreq','tda','tddft'):
            self.assertTrue(guard['rejection'](dict(h2,task=task),molecular))
        self.assertTrue(guard['rejection'](dict(h2,pyscf={'analyticGradient':True}),molecular))
        self.assertTrue(guard['rejection'](periodic,dict(pair,D={})))
        self.assertTrue(guard['rejection'](dict(periodic,optimization={'isotope':'D'}),pair))
        self.assertFalse(guard['rejection'](periodic,pair))
        self.assertFalse(guard['rejection'](h2,molecular))
        self.assertFalse(guard['rejection'](h2,dict(energyHa=-1.,converged=True)))
        # Existing policy retains explicit unconverged outputs as excluded evidence.
        excluded = dict(molecular,converged=False)
        self.assertFalse(guard['rejection'](h2,excluded))
        self.assertTrue(api['rejection'](h2,excluded))

    def test_observe_only(self):
        for phase in ('stalled','oscillating','diverging'):
            report = dict(trace=[dict(phase=phase)],warnings=['branch-change'])
            result = dict(molecular,spinSquare=.5,execution={'aether':report},frequencies=[-5.])
            self.assertFalse(guard['rejection'](h2,result))
            self.assertCountEqual(guard['observe'](h2,result),['scf-'+phase,
                'imaginary-mode-review','branch-change-review','spin-expectation-review'])
        self.assertEqual(guard['observe'](periodic,pair),['check-kpoint-refinement'])

    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'Optional PySCF not installed')
    def test_real_hydrogen(self):
        result = api['execute'](h2)
        self.assertAlmostEqual(result['energy'],-1.1167593074,places=8)
        self.assertEqual(guard['rejection'](h2,result),'')
        self.assertEqual(guard['observe'](h2,result),[])

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Optional SciPy not installed')
    def test_propagation_and_corrupted_outputs(self):
        for job in (wave,op):
            result = api['execute'](job)
            self.assertEqual(guard['rejection'](job,result),'')
            self.assertEqual(guard['observe'](job,result),['unverified-refinement'])
            if job is op:
                self.assertAlmostEqual(result['populations'][1],1.,places=10)
                result['metadata']['minEigenvalue']=-.01
            else:
                self.assertAlmostEqual(result['survival'],1.,places=10)
                result['survival']=.3
            self.assertTrue(guard['rejection'](job,result))


if __name__=='__main__':
    unittest.main()
