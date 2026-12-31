"""Polarized hydride relaxation, signed peroxide torsion and path guards."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
from pyscf import gto, lib, scf, __version__

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
module = calculate.__globals__['_engine']('neo_geometry.py')
scope = module['calculate'].__globals__
peroxide = 'H 1.70 -.32 .88;O 1.45 .03 0;O 0 0 0;H -.23 .92 .03'
methane = 'C .02 .02 0;H .63 .62 .60;H -.61 -.67 .59;H .58 -.60 -.66;H -.67 .64 -.62'
fluoride = 'C 0 0 0;H .96 0 -.35;H -.53 .91 -.36;H -.56 -.87 -.38;F .03 .03 1.37'


def torsion_sign(atoms):
    a,b,c,d = np.array([[p[k] for k in 'xyz'] for p in atoms])
    return np.sign(np.cross(a-b,d-c)@(c-b))


@unittest.skipUnless(__version__=='2.15.1' and hasattr(scf.hf.RHF,'check_linear_dependency'),'PySCF reference')
@patch.dict(os.environ, AETHER_NEO_POLAR_DIIS='auto', AETHER_OPT_METRIC='auto',
            AETHER_NEO_OPT_PATH='auto', AETHER_JOINT_NEO='1', AETHER_NEO_JOINT_GEOMETRY='1')
class PolarHydrides(unittest.TestCase):
    def test_routes(self):
        class StopBeforeSCF(Exception):
            pass

        for formula,basis,changes,expected in (
                (peroxide,'6-31g**',{},'chain'),
                (methane,'cc-pvdz',{},'valence'),
                (fluoride,'cc-pvdz',{},'plain'),
                (peroxide,'cc-pvdz',dict(AETHER_NEO_POLAR_DIIS='off'),'plain'),
                (methane,'6-31g**',dict(AETHER_OPT_METRIC='identity'),'plain'),
                (peroxide,'6-31g**',dict(AETHER_NEO_OPT_PATH='off'),'plain')):
            with self.subTest(formula=formula,basis=basis,changes=changes):
                m = gto.M(atom=formula,basis=basis,verbose=0)
                mf = scf.RHF(m)
                mf.cycles = 0
                q = dict(kind='NEO-HF',neoOptimize=True,basis=basis,nuclei=[dict(atom=1 if formula==peroxide else 2,isotope='D')])
                with patch.dict(os.environ,changes), patch.dict(scope,_isolated_clamped=lambda *_:True), \
                        patch.dict(scope,_bfgs=unittest.mock.Mock(side_effect=StopBeforeSCF)) as execution:
                    with self.assertRaises(StopBeforeSCF):
                        scope['calculate'](m,mf,q)
                    args,kwargs = execution['_bfgs'].call_args
                    actual = 'chain' if 'chain' in kwargs else 'valence' if args[4] else 'plain'
                    self.assertEqual(actual,expected)

    def test_mixed_endpoint(self):
        atoms = []
        for pt in peroxide.split(';'):
            el,*coords = pt.split()
            atoms.append(dict(el=el,**dict(zip('xyz',map(float,coords)))))
        q = dict(kind='NEO-HF',charge=0,basis='6-31g**',atoms=atoms,
                 nuclei=[dict(atom=1,isotope='D'),dict(atom=4,isotope='H')],
                 cores=1,memoryMB=768)
        with lib.with_omp_threads(1):
            a = calculate(dict(q,neoOptimize=True,steps=45),advanced=True)
            b = calculate(dict(q,gradient=True,atoms=a['atoms']),advanced=True)
        self.assertTrue(a['converged'] and b['converged'])
        self.assertEqual(a['trace'][-1]['stage'],'full-verification')
        path = a['neoGeometry']['clampedPath']
        self.assertEqual(path['metric'],'chain')
        self.assertGreater(path['projected'],0)
        self.assertEqual(torsion_sign(atoms),torsion_sign(a['atoms']))
        self.assertLessEqual(b['maxGradientHaBohr'],3.e-5)
        self.assertLess(abs(a['energyHa']-b['energyHa']),1.e-9)
        np.testing.assert_allclose(a['gradientHaBohr'],b['gradientHaBohr'],atol=1.e-8,rtol=0)
