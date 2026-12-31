"""Three-point Bloch stencil and gapped single-site BFGS initialization."""
from pathlib import Path
import copy
import math
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root/'bridge/periodic_neo.py'))
gradient = runpy.run_path(str(root/'bridge/periodic_gradient.py'))
proof = runpy.run_path(str(root/'bridge/study_checks.py'))['_stress_proof']
components = ('xx','yy','zz','yz','xz','xy')


def request():
    cell = (2.04*(1.-np.eye(3))).tolist()
    atoms = [dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=2.04,y=2.04,z=2.04)]
    return dict(kind='periodicNEO', cores=1, sites=[2], symmetry='time-reversal',
                gradient=True, fftMesh=[55]*3, memoryMB=1536, maxCycles=80,
                toleranceHa=1.e-9, kineticLattice='overlap', exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=atoms,cell=cell,mesh=[3,1,1],basis='gth-szv',precision=1.e-5),
                optimization=dict(isotope='D',atoms=[2],maxSteps=22,tolerance=1.e-6,
                                  trialIsotopeOnly=False,stressStep=.001))


class BlochAxes(unittest.TestCase):
    def test_keep_sampled_direction(self):
        q = request()
        p,b = neo['validate'](copy.deepcopy(q))
        center = {k:dict(gapEV=5.) for k in ('clamped','H','D')}
        atoms = b['atoms']
        fft = [55]*3
        def mapping():
            return gradient['_strain_axes'](p,b,atoms,fft,center,components)
        with patch.dict(os.environ,AETHER_STRAIN_AXES='auto',AETHER_BLOCH_AXES='auto'):
            maps = mapping()
            self.assertEqual(maps,{'zz':dict(source='yy',axes='xzy'),'xy':dict(source='xz',axes='xzy')})
            with patch.dict(os.environ,AETHER_BLOCH_AXES='off'):
                self.assertFalse(mapping())
            r = dict(center,geometry=dict(evaluations=[dict(atoms=atoms)]),settings=dict(p,bands=b))
            s = dict(axisReuse=maps,geometrySolves=16,fftMesh=fft,mesh=b['mesh'],
                     estimates=[dict(energiesHa=dict.fromkeys(components,1.))]*2)
            self.assertTrue(proof(q,r,s))
            maps['zz'] = dict(source='xx',axes='zyx')
            self.assertFalse(proof(q,r,s))
            maps['zz'] = dict(source='yy',axes='xzy')
            fft[2] = 57
            self.assertFalse(mapping())
            self.assertFalse(proof(q,r,s))
            fft[2] = 55
            atoms[1]['z'] = math.nextafter(2.04,3.)
            self.assertFalse(mapping())
            self.assertFalse(proof(q,r,s))
            atoms[1]['z'] = 2.04
            p['kineticLattice'] = 'other'
            self.assertFalse(mapping())

    @unittest.skipUnless(np.lib.NumpyVersion(scipy.__version__)>='1.12.0','BFGS hess_inv0')
    def test_single_mobile_site(self):
        def run(gap=5.,switch='auto',identity=False):
            q = request()
            del q['optimization']['stressStep']
            if identity:
                q['optimization']['initialMetric'] = 'identity'
            q['bands']['atoms'][1].update(x=2.09,y=2.,z=2.11)
            p,b = neo['validate'](q)
            def solve(params,cell,start):
                u = np.array([cell['atoms'][1][k]-2.04 for k in 'xyz'])
                g = u*np.array([.03,.04,.05])
                state = dict(gradientHaBohr=[(-g).tolist(),g.tolist()],gradientType='analytic',
                             gapEV=gap,metallic=False,energyHa=float(.5*g@u),trace=[{},{}],
                             translationResidualHaBohr=0.)
                return dict(H=state,D=state,clamped=state,mesh=cell['mesh'],converged=True,
                            aoEvaluation='reciprocal',fftMesh=[55]*3,warnings=[])
            with patch.dict(os.environ,AETHER_NEO_SECANT='auto',AETHER_BLOCH_BOND=switch):
                return gradient['optimize'](p,b,solve,1.)['geometry']
        g = run()
        self.assertTrue(g['converged'])
        self.assertEqual(g['initialScaleSubspace'],'bond-secant')
        self.assertEqual(g['geometrySolves'],2)
        self.assertEqual(g['rejectedTrials'],0)
        for control in (run(gap=2.),run(switch='off'),run(identity=True)):
            self.assertNotIn('initialScaleSubspace',control)
            self.assertGreater(control['geometrySolves'],2)
            self.assertTrue(control['converged'])


if __name__=='__main__':
    unittest.main()
