"""Verify exact reuse of molecular ERIs and frequency blocking in bulk optics."""
from pathlib import Path
from unittest.mock import patch
import json
import os
import runpy
import unittest

for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
from pyscf import dft, gto, lib, scf

lib.num_threads(1)
root = Path(__file__).resolve().parents[1]
photo = runpy.run_path(str(root/'bridge/photophysics.py'))
optical = runpy.run_path(str(root/'bridge/optical_bulk.py'))


class Absorption(unittest.TestCase):
    def test_imom_fixed_matrices_scope(self):
        mol = gto.M(atom='Li 0 0 0; H 0 0 1.6', basis='6-31g', verbose=0)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1e-11
        mf.kernel()
        calc = photo['calculate']
        with patch.object(mol, 'intor_symmetric', wraps=mol.intor_symmetric) as calls:
            result = calc(mol, mf, {'roots': 2})
            names = [c.args[0] for c in calls.call_args_list if c.args]
            for name in ('int1e_ovlp','int1e_kin','int1e_nuc'):
                self.assertEqual(names.count(name), 1, name)
        # An override must preserve the ordinary, nonshared UHF path.
        with patch.object(mf, 'get_hcore', wraps=mf.get_hcore) as core:
            reference = calc(mol, mf, {'roots': 2})
            self.assertEqual(core.call_count, 2)
        self.assertTrue(all(x['converged'] and x['singlet'] for x in result['states']))
        self.assertEqual(json.dumps(reference), json.dumps(result))

    def test_tda_grid_scope(self):
        bridge = root/'bridge'
        jobs = runpy.run_path(str(bridge/'jobs.py'))
        path = runpy.run_path(str(bridge/'excited_path.py'))
        mol = gto.M(atom='Li 0 0 0; H 0 0 1.6', basis='sto-3g', verbose=0)
        mf = dft.RKS(mol, xc='pbe0')
        mf.chkfile = None
        mf.grids.level = 1
        mf.conv_tol = 1e-11
        mf.kernel()
        original = mf._numint
        calc = path['calculate']
        spec = dict(method='pbe0', roots=2)
        ref = calc(mol, mf, spec)
        with patch.dict(calc.__globals__, transition=None):
            result = calc(mol, mf, spec, jobs=jobs)
        self.assertIs(mf._numint, original)
        self.assertEqual(json.dumps(ref), json.dumps(result))
        def fail():
            self.assertIsNot(mf._numint, original)
            raise RuntimeError('response interrupted')
        with patch.object(path['tdscf'], 'TDA') as make:
            make.return_value._scf = mf
            make.return_value.kernel.side_effect = fail
            with self.assertRaisesRegex(RuntimeError, 'interrupted'):
                calc(mol, mf, spec, jobs=jobs)
        self.assertIs(mf._numint, original)

    def test_sweep_reuses_one_validated_kernel(self):
        source = dict(gapsEV=[4., 5.], nKPoints=1, volumeA3=50.,
                      labels=['a','b'], dipolesBohr=[[1.,0.,0.],[0.,0.,1.]],
                      directEV=[[.2,.1],[.1,.3]], directImagEV=[[0.,-.1],[.1,0.]],
                      exchangeEV=[[.02,0.],[0.,.03]])
        options = [dict(polarization=[1,0,0], includeKernel=True),
                   dict(polarization=[0,0,1], samples=257, widthEV=.24),
                   dict(polarization=[0,1,0], energyRangeEV=[1.,9.])]
        refs = [optical['calculate'](dict(kind='opticalBulk',kernel=source,**item))
                for item in options]
        with patch.object(np.linalg,'eigh', wraps=np.linalg.eigh) as solve:
            reports = list(optical['sweep'](source, iter(options)))
            self.assertEqual(solve.call_count, 1)
        self.assertEqual(len(reports),len(refs))
        for ref, r in zip(refs,reports):
            ref.pop('elapsedSeconds')
            r.pop('elapsedSeconds')
            self.assertEqual(json.dumps(ref), json.dumps(r))
        reports[0]['kernel']['labels'][0]='changed'
        self.assertEqual(source['labels'][0], 'a')
        reports[0]['settings']['energyRangeEV'][0]=5.
        self.assertEqual(reports[1]['settings']['energyRangeEV'][0],0.)
        for bad in (dict(kernel=source), dict(widthEV=0), dict(polarization=[0,0,0])):
            with self.assertRaises(ValueError):
                list(optical['sweep'](source,[bad]))

    def test_packed_integrals_used_once(self):
        mol = gto.M(atom='O 0 0 0; H 0 .757 .586; H 0 -.757 .586',
                    basis='6-31g*', verbose=0)
        mol.incore_anyway = True
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1e-11
        mf.kernel()
        retained = mf._eri.tobytes()
        calculate = photo['calculate']
        with patch.object(mol, 'intor', wraps=mol.intor) as integrals:
            with patch.dict(calculate.__globals__, _share_integrals=lambda *_: None):
                ref = calculate(mol, mf, {'roots': 3})
            def builds():
                return sum(c.args[0]=='int2e' for c in integrals.call_args_list if c.args)
            self.assertEqual(builds(), 3)
            integrals.reset_mock()
            result = calculate(mol, mf, {'roots': 3})
            self.assertEqual(builds(), 0)
        self.assertTrue(all(s['converged'] and s['singlet'] for s in result['states']))
        self.assertEqual(json.dumps(ref, allow_nan=False), json.dumps(result, allow_nan=False))
        self.assertEqual(retained, mf._eri.tobytes())

    def test_wrong_geometry_packing_and_direct_scf(self):
        mol = gto.M(atom='Li 0 0 0; H 0 0 1.6', basis='sto-3g', verbose=0)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.kernel()
        share = photo['_share_integrals']
        for target in (scf.UHF(mol.copy()), scf.UHF(mol)):
            target.chkfile = None
            with patch.object(target, '_is_mem_enough', return_value=target.mol is not mol):
                share(mf, target)
            self.assertIsNone(target._eri)
        mol.incore_anyway = True
        for eri in (None, mf._eri[:-1], mf._eri.astype(np.float32)):
            with patch.object(mf, '_eri', eri):
                share(mf, target)
            self.assertIsNone(target._eri)

    def test_bulk_pole_order_including_singleton_tails(self):
        rng = np.random.default_rng(42)
        ev = optical['EV']
        scale = 4*np.pi*optical['BOHR_A']**3/125
        for n in (1, 128, 129, 259):
            e = rng.uniform(.5, 24., n)
            w = rng.uniform(0., 1., n)
            for samples in (2, 257, 351, 1025, 2048):
                axis = np.linspace(0., 25., samples)
                omega = (axis+1j*.15)/ev
                ref = np.ones_like(omega)
                for start in range(0,n,128):
                    sl = slice(start,start+128)
                    denom = (e[sl,None]/ev)**2-omega**2
                    ref += scale*np.sum(w[sl,None]/denom,axis=0)
                alpha = 2*axis*np.sqrt(ref).imag/optical['HBARC_EV_CM']
                eps, absorption = optical['susceptibility'](e,w,125,axis,.15)
                self.assertEqual(eps.tobytes(), ref.tobytes())
                self.assertEqual(absorption.tobytes(), alpha.tobytes())


if __name__ == '__main__':
    unittest.main()
