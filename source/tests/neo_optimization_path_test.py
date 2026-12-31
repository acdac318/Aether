"""Clamped SCF transfer is confined to verified, accepted NEO-HF geometries."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, scf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
module = calculate.__globals__['_engine']('neo_geometry.py')
scope = module['calculate'].__globals__
request = dict(kind='NEO-HF',basis='sto-3g',neoOptimize=True,cores=1,
               atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=.04,y=.768,z=.586),
                      dict(el='H',x=-.02,y=-.77,z=.592)],
               nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')])


def solve(**options):
    return calculate(copy.deepcopy(dict(request,**options)),advanced=True)


@unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
class Optimization(unittest.TestCase):
    def setUp(self):
        ctx = patch.dict(os.environ,AETHER_JOINT_NEO='1',AETHER_NEO_JOINT_GEOMETRY='1',
                         AETHER_NEO_OPT_PATH='auto',AETHER_OPT_METRIC='auto')
        ctx.start()
        self.addCleanup(ctx.stop)
        lib.num_threads(1)

    def test_reference_and_isotopes(self):
        r = solve()
        audit = r['neoGeometry']['clampedPath']
        self.assertEqual(audit['metric'],'bond')
        self.assertGreater(audit['projected'],0)
        self.assertGreater(audit['clampedCycles'],0)
        self.assertEqual(r['trace'][-1]['stage'],'full-verification')
        self.assertLessEqual(r['maxGradientHaBohr'],3e-5)
        cold = solve(atoms=r['atoms'],neoOptimize=False,gradient=True)
        self.assertNotIn('clampedPath',cold['neoGeometry'])
        self.assertLess(abs(cold['energyHa']-r['energyHa']),1.e-10)
        np.testing.assert_allclose(r['gradientHaBohr'],cold['gradientHaBohr'],atol=1.e-8,rtol=0)
        for a,b in zip(r['nuclei'],cold['nuclei']):
            self.assertEqual(a['isotope'],b['isotope'])
            for name in ('centroidA','covarianceA2','densityAO'):
                np.testing.assert_allclose(a[name],b[name],atol=1.e-8,rtol=0)
        with patch.dict(os.environ,AETHER_NEO_OPT_PATH='off'):
            old = solve()
        self.assertNotIn('clampedPath',old['neoGeometry'])
        self.assertLess(abs(r['energyHa']-old['energyHa']),2.e-9)

    def test_final_profiles_only_and_no_cross_run_template(self):
        # The optimizer can share the single-centre S and T, never the
        # potential or density, across sites with the same basis and mass.
        core = scope['neo']['mean_field'].__globals__
        seen = []
        original = core['_density_basis']
        def traced(site):
            seen.append(site['origin'].copy())
            return original(site)
        for isotope in ('H','D'):
            sites = [dict(atom=i,isotope=isotope) for i in (2,3)]
            seen.clear()
            with patch.dict(core,_density_basis=traced):
                r = solve(nuclei=sites)
            self.assertGreater(r['neoGeometry']['evaluations'],1)
            self.assertEqual(len(seen),2)
            cold = solve(nuclei=sites,atoms=r['atoms'],neoOptimize=False,gradient=True)
            for i,(a,b) in enumerate(zip(r['nuclei'],cold['nuclei'],strict=True)):
                self.assertEqual(a['isotope'],isotope)
                np.testing.assert_array_equal(seen[i],a['densityBasis']['originBohr'])
                np.testing.assert_allclose(a['profile']['densityBohr3'],b['profile']['densityBohr3'],
                                           rtol=1e-8,atol=1e-9)
                np.testing.assert_allclose(a['densityBasis']['exponents'],b['densityBasis']['exponents'],
                                           rtol=0,atol=0)
                np.testing.assert_allclose(a['densityAO'],b['densityAO'],rtol=0,atol=1e-8)

    def test_diatomic_projection_matches_independent_reference(self):
        for atom,r0,iso in [('Li',1.77,'D'),('F',1.08,'H')]:
            opts=dict(basis='6-31g',nuclei=[dict(atom=2,isotope=iso)],
                      atoms=[dict(el=atom,x=0,y=0,z=0),dict(el='H',x=0,y=0,z=r0)])
            out=solve(**opts)
            self.assertGreater(out['neoGeometry']['clampedPath']['projected'],0)
            self.assertEqual(out['trace'][-1]['stage'],'full-verification')
            with patch.dict(os.environ,AETHER_NEO_OPT_PATH='off'):
                ref=solve(**opts)
            self.assertNotIn('clampedPath',ref['neoGeometry'])
            self.assertLess(abs(ref['energyHa']-out['energyHa']),1.e-10)
            np.testing.assert_allclose(ref['gradientHaBohr'],out['gradientHaBohr'],rtol=0,atol=1.e-8)
            np.testing.assert_allclose(ref['nuclei'][0]['densityAO'],out['nuclei'][0]['densityAO'],
                                       rtol=0,atol=1.e-8)

    def test_neo_force_rows_against_complete_derivatives(self):
        from pyscf import __version__
        from pyscf.scf import _vhf
        if __version__ != '2.15.1' or not hasattr(_vhf.libcvhf, 'CVHFnr_direct_ex_drv'):
            self.skipTest('PySCF derivative shell exclusions unavailable')
        original = scope['analytic']
        translate = scope['jobs']['_translation_gradient']
        pivots = []
        def trace(grad, *args, **kwargs):
            g = translate(grad, *args, **kwargs)
            if g is not None:
                self.assertTrue(kwargs['neo_point'])
                pivots.append(g.copy())
            return g
        def checked(state, spec):
            with patch.dict(os.environ, AETHER_HF_GRADIENT='full'):
                reference, components = original(state, spec)
            with patch.dict(os.environ, AETHER_HF_GRADIENT='auto'):
                actual, parts = original(state, spec)
            np.testing.assert_allclose(actual, reference, rtol=0, atol=2.e-11)
            for key in components:
                np.testing.assert_allclose(parts[key], components[key], rtol=0, atol=2.e-11)
            if np.max(abs(actual)) <= scope['TOLERANCE']:
                np.testing.assert_array_equal(parts['electronicPointReference'],
                                              components['electronicPointReference'])
            return actual, parts
        # Both terminal shell slices and a nonterminal H/D site.
        for order in ((0,1,2), (1,0,2)):
            opts = dict(atoms=[request['atoms'][i] for i in order],basis='6-31g',
                        nuclei=[dict(atom=order.index(i)+1,isotope=iso)
                                for i,iso in ((1,'H'),(2,'D'))])
            pivots.clear()
            with patch.dict(scope, analytic=checked), patch.dict(scope['jobs'], _translation_gradient=trace):
                result = solve(**opts)
            self.assertEqual(len(pivots), len(result['neoGeometry']['frames']))
            self.assertGreater(len(pivots), 1)

    def test_singular_proposal_and_rejected_trial(self):
        propose = scope['_projected_reference']
        samples = []
        def track(m,s,c,audit):
            samples.append(c.copy())
            return propose(m,s,np.zeros_like(c) if len(samples)==1 else c,audit)
        bfgs = scope['_bfgs']
        def extra_trial(x,evaluate,accept,*args):
            def inspect(data):
                result = accept(data)
                if not samples:
                    delta = np.zeros_like(x)
                    delta[-1,2] = .04
                    evaluate(x+delta)
                return result
            bfgs(x,evaluate,inspect,*args)
        with patch.dict(scope,_bfgs=extra_trial,_projected_reference=track):
            r = solve()
        np.testing.assert_array_equal(samples[0],samples[1])
        info = r['neoGeometry']
        self.assertGreaterEqual(info['clampedPath']['coldRestarts'],1)
        self.assertGreaterEqual(info['rejectedEvaluations'],1)
        self.assertEqual(info['evaluations'],len(info['frames'])+info['rejectedEvaluations'])
        self.assertEqual(info['frames'][-1]['energyHa'],r['energyHa'])


if __name__=='__main__':
    unittest.main()
