"""Independent sine and electronic controls for radial channel propagation."""
from pathlib import Path
import sys, unittest
import numpy as np
from scipy.linalg import expm

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'bridge'))
from wave_channels import radial, propagate, free_radial_spectrum, HBAR, KINETIC


class ChannelTests(unittest.TestCase):
    def test_free_sine_spectrum(self):
        spec=dict(min=0.,max=26.,mass=.7,points=256)
        x=radial(spec); k0=4.
        psi=np.sin(k0*x)*np.exp(-.5*x*x)
        psi/=np.linalg.norm(psi)
        s=free_radial_spectrum(psi,spec)
        k=np.arange(1,257)*np.pi/26.
        analytic=(np.exp(-.5*(k-k0)**2)-np.exp(-.5*(k+k0)**2))**2
        ref=analytic/analytic.sum()
        # Density comparison using each bin's energy measure.
        self.assertLess(np.sum(abs(s['densityPerEV']*np.diff(s['edgesEV'])-ref)),1.e-12)
        self.assertAlmostEqual(s['probabilities'].sum(),1.,13)

    def test_surface_derivative(self):
        axes=[dict(min=0.,max=5.,points=21,mass=.6),dict(min=0.,max=4.,points=11,mass=2.)]
        R,r=map(radial,axes)
        g=np.sin(np.pi*r/4.)/np.sqrt(6.)
        k=np.array([2.,3.])*np.pi/5.
        w=np.array([1.,1j])/np.sqrt(2)
        f=w@np.sin(k[:,None]*R)/np.sqrt(11.)
        psi=np.outer(f,g)[:,:,None,None]
        z=2.27
        surface=dict(axis=0,positionA=z,normal=-1,
                     channels=[dict(id='v0',state=g[:,None,None],thresholdEV=.2)])
        out=propagate(axes,psi,[[0.]],j=[0],l=[0],surfaces=[surface],dtFs=.07,steps=7,stride=2)
        self.assertEqual(out['surfaces'][0]['channels'],[dict(id='v0',thresholdEV=.2)])
        e=KINETIC*(k*k/.6+(np.pi/4.)**2/2.)
        a=w*np.exp(-1j*e*out['timesFs'][:,None]/HBAR)*np.sqrt(2./5.)
        s=out['surfaces'][0]
        np.testing.assert_allclose(s['value'][:,0],a@np.sin(k*z),atol=1.e-12,rtol=0.)
        np.testing.assert_allclose(s['normalDerivative'][:,0],-a@(k*np.cos(k*z)),atol=1.e-12,rtol=0.)

    def test_centrifugal_and_phase(self):
        axes=[dict(min=.5,max=6.,points=n,mass=m) for n,m in ((19,1.),(10,.6))]
        R,r=map(radial,axes)
        u=np.linalg.qr(np.array([[1,1,1,1],[1,2,3,4],[4,1,2,0],[1,0,3,5]],float))[0]
        x=R[:,None,None]
        f=np.exp(-(x-2.)**2+1j*4*x)*np.exp(-(r[None,:,None]-1.2)**2)*u[:,2]
        f/=np.linalg.norm(f)
        v=np.array([[.07,.05j],[-.05j,.02]])
        amp=np.array([1.,1j])/np.sqrt(2)
        labels=[1,2,3,4]
        kw=dict(j=labels,l=labels,totalJ=1,parity=1,dtFs=.08,steps=13,
                angularBasis=u,configurations={'A':x<2.5,'B':x>=2.5})
        out=propagate(axes,f[...,None]*amp,v,**kw)
        base=propagate(axes,f[...,None],[[0]],**kw)
        expected=base['amplitudes']*(expm(-1j*v*13*.08/HBAR)@amp)
        np.testing.assert_allclose(out['amplitudes'],expected,atol=1.e-12,rtol=0.)
        # Coherent superposition must reconstruct the complex output.
        components=[propagate(axes,f[...,None]*a,v,**kw)['amplitudes'] for a in np.eye(2)]
        np.testing.assert_allclose(amp@np.stack(components).reshape(2,-1),
                                   out['amplitudes'].ravel(),atol=1.e-12,rtol=0.)
        np.testing.assert_allclose(sum(out['configurations'].values()),1,atol=1.e-11,rtol=0.)
        cap=propagate(axes,f[...,None]*amp,v,capEV=.2,weight=.4,**kw)
        self.assertLess(np.max(abs(cap['balanceError'])),1.e-11)
        self.assertAlmostEqual(cap['population'][-1].sum(),.4*np.exp(-2*.2*13*.08/HBAR),11)
        with self.assertRaises(ValueError):
            propagate(axes,f[...,None]*amp,v,**dict(kw,totalJ=10))
        with self.assertRaises(ValueError):
            propagate(axes,f[...,None]*amp,v,**dict(kw,angularBasis=np.ones((4,4))))


if __name__=='__main__':
    unittest.main()
