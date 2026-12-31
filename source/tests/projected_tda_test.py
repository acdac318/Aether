"""AO2MO vs response action, electronic branch and directional derivative."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from pyscf import gto, scf

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python/src'))
from aether_research.excited_path import projected_spectrum, spectrum


X = np.array([[0.,0.,0.],[1.78,.1,.05],[-.5,1.68,-.15]])
D = np.array([[[0.,0.,0.],[.2,.1,0.],[0.,0.,0.]],
              [[0.,0.,0.],[0.,0.,0.],[-.1,.3,.05]]])


def make(x, labels='OHH', basis='sto-3g'):
    mol = gto.M(atom=list(zip(labels,x)),unit='Bohr',basis=basis,verbose=0)
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1.e-13
    mf.kernel()
    return mol, mf


class ProjectedTDA(unittest.TestCase):
    def test_response_and_forces(self):
        for basis in ('sto-3g','3-21g'):
            mol, mf = make(X,basis=basis)
            a = projected_spectrum(mol,mf,3,D,solver='direct')
            json.dumps(a,allow_nan=False)
            td,_ = spectrum(mol,mf,3)
            np.testing.assert_allclose([s['energyHa'] for s in a['states']],mf.e_tot+td.e,atol=1.e-9,rtol=0.)
            self.assertLess(max(s['residualHa'] for s in a['states']),1.e-10)
            full = td.nuc_grad_method().kernel(state=1)
            np.testing.assert_allclose(a['gradientHaBohr'],full[1:],atol=1.e-7,rtol=0.)
            h = 1.e-4
            for i,v in enumerate(D):
                def energy(step):
                    m, reference = make(X+v*step,basis=basis)
                    return reference.e_tot + spectrum(m,reference,3)[0].e[0]
                derivative = (energy(h)-energy(-h))/(2*h)
                self.assertAlmostEqual(derivative,a['directionalDerivativeHa'][i],delta=2.e-6)

    def test_rotated_reordered_and_rejected(self):
        m,mf = make(X)
        a = projected_spectrum(m,mf,3,D)
        rot = np.array([[.6,0.,.8],[.8,0.,-.6],[0.,1.,0.]])
        order = [2,0,1]
        u,rf = make((X@rot+2.)[order],labels='HOH')
        b = projected_spectrum(u,rf,3,(D@rot)[:,order],previous=(m,a['transitionAO']),solver='direct')
        self.assertEqual(b['atomOrder'], [1,2,0])
        self.assertAlmostEqual(b['overlap'],1.,places=10)
        np.testing.assert_allclose(a['directionalForceHa'],b['directionalForceHa'],atol=1.e-8,rtol=0.)
        _,trans = spectrum(m,mf,3)
        with self.assertRaisesRegex(ValueError,'Ambiguous'):
            projected_spectrum(m,mf,3,D,previous=(m,(trans[0]+trans[1])/np.sqrt(2.)))
        with self.assertRaisesRegex(ValueError,'overlap'):
            projected_spectrum(m,mf,3,D,previous=(m,trans[0]*0.))
        with self.assertRaisesRegex(ValueError,'memory'):
            mf.max_memory=.0001
            projected_spectrum(m,mf,3,D,solver='direct')
