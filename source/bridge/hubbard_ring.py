"""Finite repulsive 1D Hubbard ring. Half filling, L = 4m+2, S_z = 0.

Logarithmic Lieb-Wu equations for the zero-flux ground-state branch. The
independent reference in tests/hubbard_ring_test.py instead uses site-basis
fermion hopping and a symmetry-reduced Krylov eigensolver.
"""
import math
import numpy as np


def _check(x, message):
    if not x:
        raise ValueError(message)


def _problem(job):
    _check(isinstance(job, dict) and set(job) == {'kind', 'sites', 'uOverT'}
           and job['kind'] == 'hubbardRing',
           'Only a uniform, half-filled, periodic singlet Hubbard ring is supported.')
    L, values = job['sites'], job['uOverT']
    _check(type(L) is int and 6 <= L <= 98 and L % 4 == 2,
           'Use 6, 10, 14, …, 98 sites with one electron per site on average.')
    _check(isinstance(values, list) and 1 <= len(values) <= 256
           and all(type(z) in (float, int) and .5 <= z <= 40 for z in values),
           'Choose 1–256 values of U/t from 0.5 to 40.')
    return L, list(map(float, values))


class _Ground:
    """Positive roots only. Other charge roots occur in ± pairs. One spin root is zero."""
    def __init__(self, L):
        self.L = L
        self.n = n = L // 2
        self.m = m = n // 2
        self.charge = (2*math.pi/L)*(np.arange(n)+.5)
        self.spin = (2*math.pi/L)*np.arange(1, m+1)
        self.ik = np.arange(n)
        self.il = n+np.arange(m)
        # Large-U initial guess from the continuum spin-root distribution.
        # All roots are then solved for the actual finite system and U.
        self.initial = np.r_[self.charge, 2/math.pi*np.arcsinh(np.tan(self.spin))]

    def _equations(self, x, z, derivatives):
        n, m, L = self.n, self.m, self.L
        k, a = x[:n], x[n:]  # a = Lambda / (U/4t)
        s = 4/z*np.sin(k)
        both_s = np.concatenate((s,-s))
        both_a = np.concatenate((a,-a,[0.]))
        delta = both_s[:,None]-both_a
        spin = .5*(a[:,None]-both_a)
        phase = np.arctan(delta)
        r = np.empty(n+m)
        r[:n] = k-self.charge+(2/L)*phase[:n].sum(1)
        r[n:] = -self.spin-(2/L)*(phase[:,:m].sum(0)+np.arctan(spin).sum(1))
        if not derivatives:
            return r
        # Derivatives of each negative root enter with a minus sign.
        A = (2/L)/(1+delta*delta)
        B = (1/L)/(1+spin*spin)
        charge_sum = A[:n].sum(1)
        jac = np.zeros((n+m, n+m))
        ds = 4/z*np.cos(k)
        jac[self.ik, self.ik] = 1+ds*charge_sum
        jac[:n,n:] = A[:n,m:2*m]-A[:n,:m]
        jac[n:,:n] = (A[n:,:m]-A[:n,:m]).T*ds
        jac[n:,n:] = B[:,:m]-B[:,m:2*m]
        jac[self.il, self.il] += A[:,:m].sum(0)-B.sum(1)
        rz = np.empty_like(r)
        rz[:n] = -s*charge_sum/z
        rz[n:] = (both_s@A[:,:m])/z
        return r, jac, rz

    def _regular(self, x):
        return (0 < x[0] and x[self.n-1] < math.pi and x[self.n] > 0
                and (np.diff(x[:self.n]) > 0).all() and (np.diff(x[self.n:]) > 0).all())

    def solve(self, x, z):
        """Safeguarded Newton, returning an implicit derivative at convergence."""
        for niter in range(32):
            r, jac, rz = self._equations(x, z, True)
            norm = np.max(np.abs(r))
            step = np.linalg.solve(jac, r)
            if norm < 3e-14 and np.max(np.abs(step)) < 2e-12:
                if not self._regular(x):
                    break
                return x, np.linalg.solve(jac,-rz), niter, float(norm)
            for power in range(14):
                trial = x-step*(.5**power)
                if self._regular(trial) and np.max(np.abs(self._equations(trial, z, False))) < norm:
                    x = trial
                    break
            else:
                break
        raise ArithmeticError(f'Hubbard roots unresolved for U/t={z:g}. No approximate row was substituted.')

    def sweep(self, values):
        by_ratio = {}
        x, last, slope = self.initial, None, None
        for z in sorted(set(values), reverse=True):
            steps = 0
            extra = 0
            if last is None:
                last = max(8.,z)
            # Continue from strong repulsion when the requested spacing is wide.
            retries = 0
            while True:
                # The real roots move more rapidly toward weak coupling.
                s = max((.65 if last >= 5 else .84)*last, z)
                while True:
                    guess = x
                    if slope is not None and .83*last < s:
                        guess = x+(s-last)*slope
                        if not self._regular(guess):
                            guess = x
                    try:
                        x, slope, niter, residual = self.solve(guess, s)
                        break
                    except (ArithmeticError, np.linalg.LinAlgError):
                        if retries >= 12 or last-s < 1e-8:
                            raise
                        s = (s+last)*.5
                        retries += 1
                steps += niter
                last = s
                if s == z:
                    break
                extra += 1
            k = x[:self.n]
            energy = -4*float(np.cos(k).sum())
            # Hellmann–Feynman derivative d(E/t) / d(U/t) divided by L.
            double = 4*float(np.sin(k)@slope[:self.n])/self.L
            if not (0 < double <= .25 and energy < 0):
                raise ArithmeticError('Unphysical Hubbard ground state.')
            by_ratio[z] = dict(uOverT=z, energyOverT=energy, energyPerSiteOverT=energy/self.L,
                               doubleOccupancy=double, kineticOverT=energy-z*self.L*double,
                               localMoment=1-2*double, residual=residual,
                               iterations=steps, continuationPoints=extra, retries=retries)
        return [by_ratio[z].copy() for z in values]


def calculate(job):
    L, values = _problem(job)
    rows = _Ground(L).sweep(values)
    sorted_rows = sorted(rows,key=lambda r:r['uOverT'])
    for a,b in zip(sorted_rows,sorted_rows[1:]):
        if b['energyOverT']+1e-10 < a['energyOverT'] or b['doubleOccupancy'] > a['doubleOccupancy']+1e-10:
            raise ArithmeticError('Ground-state slope or concavity check failed.')
    largest = sorted_rows[-1]
    size = math.comb(L,L//2)**2
    return dict(format='aether.hubbard-ring.v1', kind='hubbardRing',
                engine='Aether · finite Lieb–Wu equations', sites=L, electrons=L,
                filling=1, spinZ=0, boundary='periodic', flux=0,
                fixedSpinDimension=str(size), independentRoots=3*L//4,
                summary=f"{L} electrons · U/t = {largest['uOverT']:g} · double occupancy {100*largest['doubleOccupancy']:.3f}%",
                warnings=['Uniform 1D ring at zero temperature. Energies in units of hopping t.'],
                rows=rows,
                chart=dict(x=[r['uOverT'] for r in sorted_rows], xLabel='U/t', yLabel='Double occupancy (%)',
                           series=[dict(label='Interacting',values=[100*r['doubleOccupancy'] for r in sorted_rows]),
                                   dict(label='Noninteracting limit',values=[25.]*len(rows))]),
                table=dict(columns=['U/t','E/t','E/(Lt)','Double occupancy','Local moment²','Residual','Newton updates'],
                           rows=[[r[k] for k in ('uOverT','energyOverT','energyPerSiteOverT','doubleOccupancy',
                                                  'localMoment','residual','iterations')] for r in rows]))

