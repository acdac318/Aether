"""Small analytic or independent tests without external data or network."""
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.linalg import expm

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'bridge'))
from observation_wave import propagate, HBAR
from heom import HEOM, OMEGA, spectrum


def packet():
    return dict(axes=[dict(min=-4.,max=4.,points=64,mass=1.)],states=2,
                dt=.02,duration=2.,initial=dict(center=[-.25],sigma=[.3],momentum=[5],state=0),
                potential=[[0.,.24],[.24,0.]])


def regions():
    x=np.arange(-4.,4.,.125)
    left=.5*(1.-np.tanh(x/.2))
    return dict(left=left,right=1-left)


def partition(trace):
    return np.array([[r['populations'] for r in t['currents'].values()] for t in trace])


def terms(trace):
    def row(r):
        return np.array(r['kinetic'])+np.array(r['electronic']).sum(axis=-1)+np.array(r['absorber'])
    return np.array([[row(r) for r in t['currents'].values()] for t in trace])


class WaveCurrent(unittest.TestCase):
    def test_rabi_and_input_checks(self):
        q=packet()
        plain=propagate(q)
        result=propagate(q,regions=regions())
        np.testing.assert_allclose(result['populations'],plain['populations'],rtol=0,atol=2.e-13)
        for t in result['trace']:
            regions_t=list(t['currents'].values())
            kinetic=np.array([r['kinetic'] for r in regions_t])
            el=np.array([r['electronic'] for r in regions_t])
            np.testing.assert_array_equal(el,-el.transpose(0,2,1))
            np.testing.assert_allclose(kinetic.sum(axis=0),0,atol=1.e-14)
            self.assertAlmostEqual(el[:,1,0].sum(),.24/HBAR*np.sin(2*.24*t['time']/HBAR),12)
        for masks in [{},{'bad':-1},{'bad':.7},{'imag':1+.5j}]:
            with self.assertRaises(ValueError):propagate(q,regions=masks)
        with self.assertRaises(ValueError):propagate(q,checkpoint='arbitrary')

    def test_continuity_and_checkpoints(self):
        x=np.arange(-4.,4.,.125)
        v=np.zeros((64,2,2),complex)
        v[:,0,0]=.16*(x+.13)**2
        v[:,1,1]=.16*(x-.22)**2
        v[:,0,1]=1j*.32*np.exp(-x*x)
        v[:,1,0]=v[:,0,1].conj()
        errors=[]
        for h in (.08,.04,.02):
            q=dict(packet(),potential=v,dt=h)
            saved=[]
            def capture(t,start,psi,weights):
                self.assertEqual(psi.shape,(1,64,2))
                saved.append((t,np.sum(abs(psi[0])**2,axis=0)))
                psi.fill(0)  # private copy
            out=propagate(q,checkpoint=capture,regions=regions())
            plain=propagate(q)
            self.assertEqual(out['populations'],plain['populations'])
            trace=out['trace']
            np.testing.assert_allclose([s[1] for s in saved],[r['populations'] for r in trace],atol=2.e-14,rtol=0)
            p=partition(trace)
            rate=terms(trace)
            predicted=p[0]+h*.5*np.cumsum(rate[:-1]+rate[1:],axis=0)
            errors.append(np.max(abs(predicted-p[1:])))
        self.assertLess(errors[2],2.e-5)
        self.assertLess(errors[2],errors[0]/12)

    def test_batch_cap(self):
        q=packet()
        q.update(batchSize=1,products=[dict(name='sink',axis=0,side='left',start=.25,strength=.55)])
        q['initial']={'components':[dict(q['initial'],state=i,weight=i+1) for i in (0,1)]}
        saved={}
        out=propagate(q,regions=regions(),checkpoint=lambda t,i,p,w:saved.update({(t,i):(p,w)}))
        t=out['trace'][-1]
        self.assertEqual(len(saved),2*len(out['trace']))
        self.assertAlmostEqual(saved[0.,0][1][0],1/3)
        self.assertAlmostEqual(saved[0.,1][1][0],2/3)
        self.assertTrue(0<t['survival']<1)
        self.assertAlmostEqual(sum(np.linalg.norm(saved[t['time'],i][0])**2 for i in range(2)),t['survival'],12)
        self.assertAlmostEqual(terms([t]).sum(),sum(sum(r['absorber']) for r in t['currents'].values()),12)


class GaussianBath(unittest.TestCase):
    def test_analytic_dephasing(self):
        times=np.array([0.,18.,81.,180.,300.])
        bath=dict(operator=np.diag([0,1]),sigmaCm=50.,tauFs=95.)
        tau=bath['tauFs']
        cumulant=(OMEGA*50*tau)**2*(times/tau+np.expm1(-times/tau))
        exact=.5*np.exp(1j*1650*OMEGA*times-cumulant)
        errors=[]
        for depth in (2,6,10):
            system=HEOM(np.diag([0.,1650.]),[bath],depth=depth)
            result=system.trajectory(np.full((2,2),.5),times)
            self.assertLess(result['traceError'],1.e-12)
            errors.append(np.max(abs(result['reduced'][:,0,1]-exact)))
        self.assertLess(errors[-1],.005)
        self.assertLess(errors[-1],errors[1])
        self.assertLess(errors[1],errors[0])
        resumed=system.trajectory(result['ados'][2],times[2:]-times[2])
        np.testing.assert_allclose(resumed['ados'],result['ados'][2:],atol=1.e-12,rtol=0.)
        with self.assertRaises(ValueError):HEOM(np.eye(2),[bath]*10,depth=9,memoryMiB=1)
        with self.assertRaises(ValueError):HEOM(np.eye(2),[dict(bath,sigmaCm=-1)],depth=1)
        with self.assertRaises(ValueError):system.trajectory(np.diag([-.1,1.1]),times)

    def test_third_order(self):
        h=np.diag([0.,1650.])
        mu=np.array([[0,1],[1,0]],complex)
        up=np.tril(mu,-1)
        down=up.T
        rho=np.diag([1.,0.])
        axes=[[0.,1.2,3.5],[0.,9.],[0.,1.1,6.4]]
        out=HEOM(h).response(rho,mu,*axes)
        for name,a,b,c,obs in (('full',mu,mu,mu,mu),('rephasing',down,up,up,down),
                               ('nonrephasing',up,down,up,down)):
            ref=np.empty((3,2,3),complex)
            for idx in np.ndindex(ref.shape):
                r=rho
                for op,t,i in zip((a,b,c),axes,idx):
                    u=expm(-1j*h*OMEGA*t[i])
                    r=u@(1j*(op@r-r@op))@u.conj().T
                ref[idx]=np.trace(obs@r)
            np.testing.assert_allclose(out[name],ref,atol=1.e-10,rtol=0)
        # A real bath must keep ADO memory across all pulses.
        s=HEOM(h,[dict(operator=np.diag([0,1]),tauFs=95.,sigmaCm=50.)],depth=6)
        t1,t2,t3=[39.,110.,61.]
        out=s.response(rho,mu,[t1],[t2],[t3])
        r=s.prepare(rho)
        for op,t in zip((down,up,up),(t1,t2,t3)):
            r=s.advance(1j*(op@r-r@op),t)
        self.assertAlmostEqual(out['rephasing'][0,0,0],np.trace(down@r[0]),12)

    def test_fourier_signs(self):
        t=np.arange(32)*2
        k=4
        freq=2*np.pi*k/(2*len(t))
        h=np.diag([0,freq/OMEGA])
        r=HEOM(h).response(np.diag([1,0]),[[0,1],[1,0]],t,[0],t)
        f=spectrum(r)
        for name in ('rephasing','nonrephasing'):
            i,_,j=np.unravel_index(np.abs(f[name]).argmax(),f[name].shape)
            self.assertAlmostEqual(f['excitationCm'][i],freq/OMEGA,10)
            self.assertAlmostEqual(f['detectionCm'][j],freq/OMEGA,10)


if __name__=='__main__':
    unittest.main()
