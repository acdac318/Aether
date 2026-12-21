"""Independent small-system tests, no electronic software or network required."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'bridge'))
import observation_esipt as es
import quantum_observation


def fixture():
    x = np.linspace(-.6, 1., 17)
    f = np.column_stack((.03 - .1*x + .013*x*x, .1*x+.04*x*x))
    model = dict(xA=x.tolist(), groundEV=(5*x*x).tolist(), excitedEV=(10+2*(x-.4)**2).tolist(),
                 oscillatorStrength=[.2]*len(x), dividingSurfaceA=.2,
                 bath=dict(xA=x.tolist(), gradients=f.tolist(), omegaPerFs=[.2,.4]))
    return dict(kind='quantumObservation', engine='esipt', model=model,
                settings=dict(grid=63, dtFs=.025, steps=240, stride=4, temperatureK=0, replicas=0, seed=15))


class ExcitedTransfer(unittest.TestCase):
    def test_independent_coupled_ode(self):
        m = es.prepare(fixture()['model'], es.MASS['H'], 31)
        y0 = np.r_[m['psi'], .001, .1, .2, -.1].astype(complex)
        init = y0[-4:].real.reshape(2,1,2)
        t = es.HBAR**2 / (2*es.MASS['H']*es.U*.05**2)
        h = np.diag(2*t+m['v'])-t*(np.eye(31,k=-1)+np.eye(31,k=1))

        def derivative(_, y):
            psi, q, p = y[:-4], y[-4:-2], y[-2:]
            return np.r_[-1j*(h@psi+(m['f']@q)*psi)/es.HBAR, p,
                         -m['w']**2*q-abs(psi)**2@m['f']]

        ref = solve_ivp(derivative, (0.,3.), y0, method='DOP853', rtol=1e-12, atol=1e-14)
        self.assertTrue(ref.success)
        expected = abs(ref.y[:-4,-1])**2 @ m['obs']
        errors=[]
        for steps in (150,300):
            data,norm,de = es.evolve(m, init, 3./steps, steps, 10)
            errors.append(np.max(abs(data[-1,0]-expected)))
            self.assertLess(norm, 1.e-12)
            self.assertLess(de, 1.e-6)
        self.assertLess(errors[1], errors[0]*.26)
        self.assertLess(errors[1], 1.e-6)

    def test_uncoupled_matches_matrix_exponential(self):
        m=es.prepare(fixture()['model'], es.MASS['D'], 31, True)
        t=es.HBAR**2/(2*es.MASS['D']*es.U*.05**2)
        h=np.diag(2*t+m['v'])-t*(np.eye(31,k=-1)+np.eye(31,k=1))
        init=es.sample(m['w'], 0, 0, 0)
        expected=abs(expm(-1j*h*.5/es.HBAR)@m['psi'])**2@m['obs']
        z,_,_=es.evolve(m,init,.002,250,10)
        np.testing.assert_allclose(z[-1,0], expected, rtol=0, atol=1e-7)

    def test_paired_replicas_and_fusion(self):
        job=fixture()
        job['settings'].update(replicas=5, temperatureK=298.15)
        fast=quantum_observation.calculate(job)
        for k in ('H','D'):
            ref=es.propagate(job['model'], k, job['settings'], reference=True)
            np.testing.assert_allclose(fast[k]['trace'], ref['trace'], rtol=0, atol=2e-13)
            self.assertLess(fast[k]['normDrift'], 1e-11)
            self.assertIsNone(fast[k]['transferQuantumYield'])
        self.assertAlmostEqual(fast['H']['memory0PerFs2']/fast['D']['memory0PerFs2'],
                               es.MASS['D']/es.MASS['H'], places=12)
        self.assertIsNone(fast['converged'])

    def test_never_ignore_a_requested_drive_or_custom_rate(self):
        job=fixture()
        job['light']={'pulses':[]}
        with self.assertRaises(ValueError):
            es.compute(job)
        job=fixture()
        job['model']['bath']['gamma']=.1
        with self.assertRaises(ValueError):
            es.compute(job)

    def test_memory_and_integrated_friction(self):
        w=np.array([.16,.31])
        g=np.array([.15,.43])
        times=np.linspace(0,20,401)
        gamma,drag=es.kernel(w,g,2.,times)
        self.assertAlmostEqual(gamma[0],sum((g/w)**2)/(2*es.U))
        from scipy.integrate import simpson
        self.assertAlmostEqual(simpson(gamma*(1-times/20), x=times), drag[-1], places=9)
        self.assertEqual(drag[0],0.)

    def test_internal_modes_and_zero_rigid_force(self):
        xyz=np.array([[0.,0,0],[2.,0,0],[.1,1,0],[.75,.1,0]])
        force=np.zeros((3,4,3))
        force[:,:3] = [1.,0,0]
        model=es.moving_bath([12.]*3, xyz, np.eye(12), [-.1,0,.1], force, 0, 1)
        self.assertEqual(len(model['omegaPerFs']),3)
        np.testing.assert_allclose(model['gradients'],0,atol=1.e-13)
        with self.assertRaises(ValueError):
            es.moving_bath([12.]*3,xyz,-np.eye(12),[-.1,0,.1],force,0,1)

    def test_invalid_data_and_no_extrapolation(self):
        for field, bad in [('omegaPerFs', [0,.2]), ('xA', [-.1,0,.1]), ('gradients', [[1,1]])]:
            job=fixture()
            job['model']['bath'][field]=bad
            with self.assertRaises(ValueError):
                es.compute(job)
        for key,value in [('relaxationPerFs',.05),('stride',7),('temperatureK',298),('grid',3)]:
            job=fixture()
            job['settings'][key]=value
            with self.assertRaises(ValueError):
                es.compute(job)
        self.assertIsNone(es.crossing([0,1,2],[0,.1,.2],.4))


if __name__ == '__main__':
    unittest.main()
