"""One-loop prefactors and an independent two-coordinate quantum calculation."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest

for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.constants import hbar, atomic_mass, elementary_charge
from scipy.linalg import eigh, null_space

root = Path(__file__).resolve().parents[1]
sample = json.loads((root/'examples/instanton-splitting.json').read_bytes())
engine = runpy.run_path(str(root/'bridge/instanton.py'))
calculate = engine['calculate']


def quantum_doublet(mass, n, m):
    """Independent Galerkin solution in a product of oscillator bases.

    Construct polynomial matrix powers before cropping to avoid losing
    paths via omitted oscillator levels. Use SI constants and this example's
    potential directly, with no Hessians, path or mass code from the engine.
    """
    def operators(count, length, u):
        i = np.arange(count+4)
        a = np.diag(np.sqrt(i[1:]),1)
        q = length*(a+a.T)/np.sqrt(2.)
        h2 = hbar**2/(u*atomic_mass*elementary_charge*1.e-20)
        kinetic = h2/(4*length**2)*(np.diag(2*i+1)-a@a-a.T@a.T)
        return q,kinetic
    x,tx = operators(n,.125,mass)
    y,ty = operators(m,(hbar**2/(12*atomic_mass*12*elementary_charge*1.e-20))**.25,12.)
    shape = np.eye(n+4)-x@x/.42**2
    hx = tx+(.36+6*.08**2)*(shape@shape)
    hy = ty+6*(y@y)
    h = np.kron(hx[:n,:n],np.eye(m))+np.kron(np.eye(n),hy[:m,:m])
    h += 12*.08*np.kron(shape[:n,:n],y[:m,:m])
    low = eigh(h,eigvals_only=True,subset_by_index=(0,1))
    return float(low[1]-low[0])


class Splitting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study = runpy.run_path(str(root/'bridge/study_api.py'))
        cls.report = study['execute'](dict(sample,spectralCheck=True))

    def test_projected_minor_against_dense(self):
        rng = np.random.default_rng(8721)
        n = 17
        tangent = rng.normal(size=n)
        tangent /= np.linalg.norm(tangent)
        q = null_space(tangent[None,:])
        block = rng.normal(size=(n-1,n-1))
        a = q@(np.eye(n-1)+block.T@block)@q.T
        a += np.outer(tangent,tangent)*1.e-10
        pin = rng.normal(size=n)*.001 + tangent
        reference = null_space(pin[None,:])
        sign,expected = np.linalg.slogdet(reference.T@a@reference)
        self.assertEqual(sign,1.)
        bands = np.zeros_like(a)
        for i in range(n):
            bands[i,:n-i] = np.diag(a,-i)
        logdet,_,_,_ = engine['_fluctuation_logdet'](bands,pin,1.)
        self.assertAlmostEqual(logdet,expected,places=11)
        with self.assertRaises(np.linalg.LinAlgError):
            engine['_fluctuation_logdet'](np.zeros_like(a),pin,1.)

    def test_analytic_quartic_and_inert_spectator(self):
        j = copy.deepcopy(sample)
        j['coordinates'][1].pop('shiftsA')
        j['coordinates'][0]['deuterate']=False
        r = calculate(j)
        self.assertTrue(r['converged'],r['warnings'])
        mass = 1.007825*atomic_mass
        x = .42e-10
        barrier = .36*elementary_charge
        omega = np.sqrt(8*barrier/(mass*x*x))
        action = 4*x*np.sqrt(2*mass*barrier)/(3*hbar)
        exact = 2*hbar*omega*np.sqrt(6*action/np.pi)*np.exp(-action)/elementary_charge
        f = r['H']['fluctuations']
        self.assertAlmostEqual(f['splittingEV']/exact,1.,delta=.004)
        self.assertAlmostEqual(f['splittingEV']*elementary_charge/(2*np.pi*hbar*f['splittingHz']),1.,delta=1.e-8)
        study = runpy.run_path(str(root/'bridge/study_api.py'))
        self.assertEqual(study['extract'](r)['H.splittingEV'],f['splittingEV'])

    def test_coupled_against_quantum(self):
        r = self.report
        self.assertTrue(r['converged'],r['warnings'])
        self.assertEqual(r['physicalConvergence'],'unresolved')
        json.dumps(r,allow_nan=False)
        for label,mass in [('H',1.007825),('D',2.014102)]:
            f = r[label]['fluctuations']
            self.assertTrue(f['converged'])
            self.assertLess(max(f['beadLogChange'],f['durationLogChange']),.01)
            medium = quantum_doublet(mass,48,8)
            fine = quantum_doublet(mass,64,12)
            print(label,'quantum (eV)',medium,fine,'one-loop (eV)',f['splittingEV'],
                  'relative difference',f['splittingEV']/fine-1)
            self.assertLess(abs(medium/fine-1),1.e-4)
            direct = r[label]['spectralCheck']
            self.assertTrue(direct['converged'])
            self.assertAlmostEqual(direct['splittingEV']/fine,1.,delta=1.e-6)
            self.assertAlmostEqual(direct['relativeInstantonError'],f['splittingEV']/fine-1,delta=1.e-6)
            # This comparison records the method error, not a convergence tolerance.
            self.assertLess(abs(f['splittingEV']/fine-1),.3)

    def test_unresolved_duration_and_invalid_symmetry(self):
        j = copy.deepcopy(sample)
        j['coordinates'][0]['deuterate']=False
        r = calculate(dict(j,durationFs=15.,beadCounts=[33,65]))
        self.assertFalse(r['converged'])
        self.assertFalse(r['H']['fluctuations']['converged'])
        self.assertNotIn('splittingHz',r['H']['fluctuations'])
        j['coordinates'][1]['endA']=.1
        with self.assertRaisesRegex(ValueError,'drift or shifts'):
            calculate(j)
        j['coordinates'][1]['endA']=0.
        j['coordinates'].append(dict(j['coordinates'][0],label='new'))
        with self.assertRaisesRegex(ValueError,'positive couplings'):
            calculate(j)


if __name__=='__main__':
    unittest.main()
