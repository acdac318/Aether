"""Projection of radial waves onto a nonorthogonal complex channel span."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bridge"))
from wave_channels import radial, propagate


class NonorthogonalChannels(unittest.TestCase):
    def setUp(self):
        self.axes = [dict(min=0.,max=5.,points=21,mass=.6),
                     dict(min=0.,max=4.,points=11,mass=2.)]
        R, r = map(radial, self.axes)
        g = np.sin(np.pi*r/4.)/np.sqrt(6.)
        self.basis = np.einsum("r,ab->rab",g,np.eye(2)).reshape(22,2)
        f = np.sin(np.pi*R/5)+1j*np.sin(2*np.pi*R/5)
        self.psi = np.outer(f,self.basis @ np.array([1.,.4j])).reshape(21,11,1,2)
        self.mix = np.array([[1.,.35+.28j],[.15j,.7]],complex)

    def project(self, mix, mode=None, second=.2):
        b = self.basis @ mix
        channels = [dict(id=str(i),state=b[:,i].reshape(11,1,2),thresholdEV=e)
                    for i,e in enumerate((.2,second))]
        surface = dict(axis=0,positionA=2.11,normal=1,channels=channels)
        if mode is not None:
            surface["orthogonalization"] = mode
        out = propagate(self.axes,self.psi,[[.1,.1j],[-.1j,.02]],j=[0],l=[0],
                        dtFs=.07,steps=9,stride=2,surfaces=[surface])
        return out["surfaces"][0]

    def test_complex_span(self):
        ref = self.project(np.eye(2))
        proj = self.project(self.mix,"lowdin")
        np.testing.assert_allclose(proj["gram"],self.mix.conj().T@self.mix,rtol=0,atol=1e-12)
        for dual,field in [("dualValue","value"),("dualNormalDerivative","normalDerivative")]:
            np.testing.assert_allclose(proj[dual]@self.mix.T,ref[field],rtol=0,atol=1e-12)
            np.testing.assert_allclose(np.sum(abs(proj[field])**2,axis=1),
                                       np.sum(abs(ref[field])**2,axis=1),rtol=0,atol=1e-12)
        flux = ref["currentPerFs"].sum(axis=1)
        self.assertGreater(np.max(abs(flux)),1e-6)
        np.testing.assert_allclose(proj["currentPerFs"].sum(axis=1),flux,rtol=0,atol=1e-12)

    def test_default_and_degeneracy_checks(self):
        for mix,mode,e in [(self.mix,None,.2),(self.mix,"lowdin",.3),
                           (self.mix,"unknown",.2),(np.ones((2,2)),"lowdin",.2),
                           (np.diag([1.,1e-6]),"lowdin",.2)]:
            with self.subTest(mix=mix,mode=mode,e=e), self.assertRaises(ValueError):
                self.project(mix,mode,e)


if __name__ == "__main__":
    unittest.main()
