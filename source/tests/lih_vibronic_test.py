"""Regression tests for the standalone LiH isotope-response models."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import json
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

V=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'lih_vibronic.py'))


class ResponseChecks(unittest.TestCase):
    def test_bad_geometry_or_stencil(self):
        for p in (dict(mesh=3),dict(step=0),dict(cutoff=700),dict(dk=np.inf),dict(reference=1)):
            with self.assertRaises(ValueError):V['calculate'](**p)

    def test_valleys_fold_exactly(self):
        for n in (2,4,6,8,10,12):
            for tag in ('G','X','L'):
                star=list(V['fold'](tag,n))
                self.assertEqual(sum(m for _,m,_ in star),3)
                self.assertAlmostEqual(sum(w for _,_,w in star),1)
                self.assertEqual(max(m for _,m,_ in star),2 if tag=='X' else 1)

    def test_unstable_and_disconnected_modes(self):
        data={}
        for tag,counts in V['DEGENERACIES'].items():
            points={}
            for i,_ in enumerate(counts):
                for key in ('H','Li','both'):
                    points[str(i)+key]=dict(screenedHaBohr2=2. if key=='both' else 1.,gapEVBohr2=0.)
            data[tag]=dict(points=points)
        # One optical oscillator with unit curvature for the relative coordinate.
        entry=data['G']['points']['0H']
        entry['gapEVBohr2']=1.
        res=V['harmonic'](data)
        for label,m in V['MASS'].items():
            mu=m*V['LI_MASS']*V['AMU']/(m+V['LI_MASS'])
            self.assertAlmostEqual(res[label]['correctionEV'],3/(32*np.sqrt(mu)))
            self.assertEqual(sum(l['multiplicity'] for l in res[label]['modes']),45)
        entry['screenedHaBohr2']=-.01
        res=V['harmonic'](data)
        self.assertEqual(res['status'],'unstable')
        self.assertIsNone(res['shiftDminusHmeV'])
        self.assertLess(res['H']['modes'][0]['frequencyTHz'],0.)
        json.dumps(res,allow_nan=False)

    def test_polar_analytic_and_nonpolar_limit(self):
        p=dict(epsilonInfinity=3.,effectiveChargeH=-1.,volumeBohr3=115.,forceHaBohr2=.01,
               massElectronUnits={k:dict(electron=1.,hole=1.) for k in ('longitudinal','transverse')})
        a=V['frohlich'](p)
        self.assertAlmostEqual(a['epsilonStatic']/3.,(a['H']['loTHz']/a['H']['toTHz'])**2)
        omega=a['H']['loTHz']/V['THZ']
        self.assertAlmostEqual(a['H']['correctionEV'],-np.sqrt(2*omega)*(1/3.-1/a['epsilonStatic'])*V['HA'])
        self.assertGreater(a['shiftDminusHmeV'],0)
        p['effectiveChargeH']=0.
        self.assertEqual(V['frohlich'](p)['shiftDminusHmeV'],0.)

    def test_deformed_direct_vs_reduced(self):
        C=V['Crystal']
        h=.01/V['BOHR']
        for tag,d in [('G',0),('X',1),('L',0)]:
            fast=C(4.08,tag,d,0.,h,'gth-dzvp',2,10.).solve()
            slow=C(4.08,tag,d,0.,-h,'gth-dzvp',2,10.).solve(fast=False,symmetry=False)
            self.assertLess(abs(fast['energyHa']-slow['energyHa']),1e-8)
            self.assertLess(abs(fast['xGapEV']-slow['xGapEV']),2e-5)

    def test_coarse_imaginary_to_blocks_polar(self):
        with self.assertRaisesRegex(ValueError,'Imaginary TO'):
            V['calculate'](method='polar',mesh=2,cutoff=14)

    def test_occupied_handoff_and_inversion(self):
        # Test both the real TRIM gauge and the generic complex branch
        # against separately converged, oppositely displaced electrons.
        def crystal(sign):
            return V['Crystal'](4.08,'G',0,0.,sign*.01/V['BOHR'],'gth-dzvp',4,10.)
        plus,minus=crystal(1),crystal(-1)
        a=plus.solve(keep_occupied=True)
        b=minus.solve(fast=False)
        self.assertLess(abs(a['energyHa']-b['energyHa']),1e-10)
        reverse=V['lr']['indices'](-plus.index,plus.shape)
        np.testing.assert_allclose(plus.rho[reverse],minus.rho,rtol=0,atol=1e-10)
        self.assertEqual(len(plus.occupied),a['nK'])
        self.assertFalse(minus.occupied)
        kinds=set()
        for k,_,_ in plus.field_grid[0]:
            psi=plus.occupied[tuple(k)]
            kinds.add(np.isrealobj(psi))
            if np.isrealobj(psi):
                psi=psi*np.exp(-2j*np.pi*(plus.index@(k/np.array(plus.shape))))[:,None]
            a0,t,_=minus.make_orbitals(k,False)
            _,u=np.linalg.eigh(t+a0.conj().T@(minus.potential[:,None]*a0))
            target=a0@u[:,:minus.no]
            # Projector actions are invariant to phases and occupied rotations.
            inv=psi[reverse].conj()
            self.assertLess(np.linalg.norm(target-inv@(inv.conj().T@target)),1e-8)
        self.assertEqual(kinds,{False,True})

    def test_projector_rebuild_when_handoff_is_unavailable(self):
        cls=V['Crystal']
        solve=cls.solve
        def discard(self,*args,**kwargs):
            r=solve(self,*args,**kwargs)
            self.occupied.clear()
            return r
        with patch.object(cls,'solve',discard):
            r=V['calculate'](method='polar',mesh=4,cutoff=14.)
        self.assertAlmostEqual(r['polar']['effectiveChargeH'],-1.47825441892,places=8)
        self.assertAlmostEqual(r['frohlich']['shiftDminusHmeV'],22.8740704,places=5)

    def test_end_to_end_and_variational_checks(self):
        p=V['calculate'](method='polar',mesh=4,cutoff=14)
        self.assertEqual(p['physicalConvergence'],'unresolved')
        self.assertLess(p['polar']['fieldResidual'],1e-8)
        self.assertLess(p['polar']['effectiveChargeH'],0)
        self.assertLess(p['polar']['epsilonInfinity'],p['polar']['independentEpsilon'])
        self.assertAlmostEqual(p['frohlich']['shiftDminusHmeV'],22.8740704,places=3)
        json.dumps(p,allow_nan=False)


if __name__=='__main__':unittest.main()
