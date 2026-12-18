"""Small deterministic tests for the screened exchange analysis."""
import unittest
import runpy
from pathlib import Path
import numpy as np
from scipy import fft

app = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/lih_screened.py'))


class ScreeningTests(unittest.TestCase):
    def test_competing_paths(self):
        from unittest.mock import patch
        solve=app['isotope_pair']
        calls=[]
        def stub(lattice):
            calls.append(lattice)
            return dict(states={'H':dict(gapEV=lattice), 'D':dict(gapEV=1.1*lattice)},
                        differencesMeV=dict(gapEV=100*lattice))
        with patch.dict(solve.__globals__,calculate=stub):
            self.assertTrue(solve(4.,4.)['shared'])
            x=solve(4.,3.95)['componentsMeV']['gapEV']
            self.assertEqual(calls,[4.,4.,3.95])
            self.assertAlmostEqual(x['total'],345.)
            self.assertAlmostEqual(x['crossTerm'],-5.)
            for key in ('changeMassFirst','changeLatticeFirst'):
                self.assertAlmostEqual(sum(x[key].values()),x['total'])

    def test_single_transition(self):
        # epsilon(s) = 1 + A/(D+s) for a single oscillator.
        volume, d, c, strength = 33., .2, .25, 1.2
        a = 16*np.pi/(3*volume)*strength
        alpha = 2*d/(np.sqrt((d+a-c)**2+4*d*c) + d+a-c)
        r = app['_screen']([(np.array([strength]),np.array([d]))],c,volume)
        self.assertAlmostEqual(r['fraction'], alpha, places=12)
        self.assertAlmostEqual(r['epsilonPBE'],1+a/d, places=12)

    def test_oscillator_one_pole(self):
        volume, d, c, strength = 33., .2, .25, 1.2
        a = 16*np.pi/(3*volume)*strength*d
        # (alpha-1)(d+alpha*c)^2 + alpha*a = 0
        roots=np.roots([c*c,2*c*d-c*c,d*d-2*c*d+a,-d*d])
        real=[z.real for z in roots if 0<z.real<=1 and abs(z.imag)<1e-10]
        self.assertEqual(len(real),1)
        r=app['_oscillator_response']([(np.array([[np.sqrt(strength)]]),np.array([d]))],c,volume)
        self.assertAlmostEqual(r['fraction'],real[0],places=12)
        self.assertAlmostEqual(r['effectiveElectronCount'],4*d*strength/3,places=12)
        self.assertAlmostEqual(r['epsilonInitial'],1+a/d**2,places=12)

    def test_oscillator_body(self):
        rng=np.random.default_rng(2154)
        x=rng.normal(size=(27,4))+1j*rng.normal(size=(27,4))
        d=np.linspace(.12,1.2,len(x))
        for shift in [0.,.18]:
            r=app['_oscillator_response']([(x[:16],d[:16]),(x[16:],d[16:])],shift,32.)
            e=np.eye(4)+np.pi/6*(x.conj().T@(x*(d/(d+shift*r['fraction'])**2)[:,None])).real
            self.assertAlmostEqual(np.linalg.inv(e)[0,0],r['fraction'],places=12)
            if not shift:
                ref=app['_screen_body']([(x,d)],shift,32.,3)
                self.assertAlmostEqual(r['fraction'],ref['fraction'],places=12)

    def test_invalid_switches(self):
        for bad in [dict(isotope='T'),dict(oscillator='False'),dict(local_fields=3)]:
            with self.assertRaises((ValueError,TypeError)):
                app['calculate'](**bad)
        with self.assertRaises(ValueError):
            app['isotope_pair'](4.,4.,isotope='D')

    def test_mesh_budget(self):
        from unittest.mock import patch
        solve=app['calculate']
        for n in (True, 1, 3, 4., -6):
            with self.assertRaises(ValueError):
                solve(mesh=n)
        with self.assertRaises(MemoryError):
            solve(mesh=2048)
        # The general-purpose preset originally ended at 14. Larger valid
        # grids reach Response's basis-dependent allocation checks.
        def probe(p):
            self.assertEqual(p['mesh'],16)
            raise StopIteration
        with patch.dict(solve.__globals__['gr'],Response=probe):
            with self.assertRaises(StopIteration):
                solve(mesh=16)

    def test_local_field_limit(self):
        # Compare Schur-complement evaluation with inversion of the
        # complete matrix. A microscopic basis change must leave it invariant.
        rng = np.random.default_rng(482)
        v = rng.normal(size=(9,4))
        d = np.linspace(.1,.9,len(v))
        q,_ = np.linalg.qr(rng.normal(size=(3,3)))
        for t in [v,np.column_stack((v[:,0],v[:,1:]@q))]:
            r = app['_screen_body']([(t,d)],.13,32.,3)
            e = np.eye(4) + np.pi/6*(v.T@(v/(d[:,None]+.13*r['fraction'])))
            self.assertAlmostEqual(np.linalg.inv(e)[0,0],r['fraction'],places=12)

    def test_vector_star_projection(self):
        lattice = 9.
        cell = (1-np.eye(3))*lattice/2
        class Solver:
            class cell:
                @staticmethod
                def lattice_vectors():
                    return cell
        n = 12
        iset = np.array(np.meshgrid(*[fft.fftfreq(n)*n]*3,indexing='ij')).reshape(3,-1).T
        g = iset@np.linalg.inv(cell).T*2*np.pi
        rows, vec, shell = app['_star_fields'](Solver(),g,24)
        self.assertEqual(shell[:3],[3,4,8])
        columns = vec*np.linalg.norm(g[rows],axis=1)[None,:,None]
        u = columns.transpose(0,2,1).reshape(-1,len(rows))
        np.testing.assert_allclose(u@u.T,np.eye(len(u)),atol=1.e-12)


if __name__=='__main__':
    unittest.main()
