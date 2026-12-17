"""Analytic H2 RHF/STO-3G potential, radial derivative and orbital curvatures.

The restricted gerade solution is fixed by inversion in this two-function space.
Evaluate all integrals at every distance. Never substitute this specialized
path for arbitrary SCF, other basis sets, an external field or an open shell.
"""
from functools import lru_cache
import math
from time import perf_counter

import numpy as np
from scipy.special import erf

BOHR_A = 0.52917721092  # agree with PySCF 2.15 unit convention
# Published STO-3G, H 1s, normalized primitive convention.
PRIMITIVES = ((3.42525091, .15432897), (.62391373, .53532814), (.16885540, .44463454))
ENGINE = 'Aether · symmetric H₂ RHF/STO-3G'
LIMIT = 100000


@lru_cache(maxsize=1)
def _plan():
    """Gaussian products at centers 0 and R, in units of R.

    An operator term j is (w_j + v_j s) exp(-a_j s) F0(b_j s) where
    s = R² in bohr². Constants are determined only by the basis.
    """
    pairs = []
    for a, ca in PRIMITIVES:
        for b, cb in PRIMITIVES:
            p = a + b
            pairs.append((p, a*b/p, b/p, ca*cb*(2*math.sqrt(a*b)/p)**1.5))
    norm = math.fsum(t[3] for t in pairs)
    pairs = [(p, mu, f, c/norm) for p, mu, f, c in pairs]
    rows = []
    # S_AB, h_AA, h_AB, (AA|AA), (AA|BB), (AA|AB), (AB|AB)
    for k in range(7):
        row = {}

        def add(a, b, w, v=0.):
            key = (a, b)
            x, y = row.get(key, (0., 0.))
            row[key] = (x+w, y+v)

        for p, mu, f, c in pairs:
            if k == 0:
                add(mu, 0., c)
            elif k in (1, 2):
                t = 0. if k == 1 else mu
                add(t, 0., 3*mu*c, -2*mu*t*c)
                attraction = -2*c*math.sqrt(p/math.pi)
                if k == 1:
                    add(0., 0., attraction)
                    add(0., p, attraction)
                else:
                    # Both nuclei give equal sums over ordered primitive pairs.
                    add(mu, p*f*f, 2*attraction)
            else:
                for q, nu, g, d in pairs:
                    rho = p*q/(p+q)
                    decay = (0., 0., nu, mu+nu)[k-3]
                    separation = (0., 1., g, f-g)[k-3]
                    add(decay, rho*separation**2, 2*c*d*math.sqrt(rho/math.pi))
        rows.append(row)
    # Share exponentials and Boys factors that appear in more than one integral.
    keys = sorted(set().union(*rows))
    a, ia = np.unique([key[0] for key in keys], return_inverse=True)
    b, ib = np.unique([key[1] for key in keys], return_inverse=True)
    indices = [np.array([keys.index(key) for key in row]) for row in rows]
    weights = [np.array(list(row.values()), dtype=float).T for row in rows]
    return a, ia, b, ib, indices, weights


def _block(distances):
    r = distances / BOHR_A
    s = r*r
    a, ia, b, ib, indices, weights = _plan()
    decay = np.exp(-a[:, None]*s)
    # Boys F0(t) and d F0(b*s)/ds. Explicit b=0 element handles co-centered pairs.
    z = np.sqrt(b[1:, None])*r
    boys = np.ones((len(b), len(s)))
    boys[1:] = (.5*math.sqrt(math.pi))*erf(z)/z
    terms = decay[ia]*boys[ib]
    dterms = decay[ia]*((np.exp(-b[:, None]*s)-boys)/(2*s))[ib] - a[ia, None]*terms
    values, derivatives = [], []
    for ids, (w, v) in zip(indices, weights):
        basis = terms[ids]
        dbasis = dterms[ids]
        val, grad = w @ basis, w @ dbasis
        if np.any(v):
            linear = v @ basis
            val += s*linear
            grad += linear+s*(v @ dbasis)
        values.append(val)
        derivatives.append(grad)
    overlap, haa, hab, U, J, K, L = values
    ds, daa, dab, dU, dJ, dK, dL = derivatives
    plus = 1+overlap
    minus = 1-overlap
    # g = (A+B)/sqrt(2+2S) and u = (A-B)/sqrt(2-2S).
    hg = (haa+hab)/plus
    hu = (haa-hab)/minus
    G = (U+J+4*K+2*L)/(2*plus**2)  # (gg|gg)
    C = (U+J-2*L)/(2*plus*minus)   # (gg|uu)
    X = (U-J)/(2*plus*minus)       # (gu|gu)
    homo = hg+G
    lumo = hu+2*C-X
    energy = 2*hg+G + 1/r
    dhg = (daa+dab-hg*ds)/plus
    dG = (dU+dJ+4*dK+2*dL)/(2*plus**2) - 2*G*ds/plus
    gradient = (2*r*(2*dhg+dG) - 1/s)/BOHR_A
    # Curvature d²E/dθ², θ in radians. The alpha and beta orbitals rotate
    # together for RHF and in opposite directions toward broken symmetry.
    base = hu-hg+C-G
    return np.column_stack((energy, gradient, homo, lumo, 4*(base+2*X), 4*(base-2*X)))


def scan(distances_a):
    """Float64 columns in the order specified by FIELDS. O(number of points)."""
    x = np.asarray(distances_a)
    if x.ndim != 1 or not 1 <= x.size <= LIMIT or x.dtype.kind not in 'iuf':
        raise ValueError('Provide a vector of 1 to 100000 distances in angstrom.')
    if not np.all(np.isfinite(x)) or np.any(x < .1) or np.any(x > 50.):
        raise ValueError('H2 separation must be between 0.10 and 50 angstrom.')
    x = x.astype(np.float64, copy=False)
    y = np.empty((len(x), 6))
    for i in range(0, len(x), 1024):
        y[i:i+1024] = _block(x[i:i+1024])
    if not np.all(np.isfinite(y)):
        raise ArithmeticError('Non-finite H2 integral or derivative.')
    return y


FIELDS = ('energyHa', 'gradientHaPerA', 'homoHa', 'lumoHa',
          'internalCurvatureHa', 'externalCurvatureHa')


def calculate(request):
    if (not isinstance(request, dict) or set(request) != {'kind', 'distancesA'}
            or request['kind'] != 'symmetricScan'):
        raise ValueError('Only symmetricScan for isolated neutral singlet H2, RHF/STO-3G, is supported.')
    x = request['distancesA']
    if (not isinstance(x, list) or not 1 <= len(x) <= LIMIT or
            not all(type(v) in (float, int) for v in x)):
        raise ValueError('distancesA must be a non-empty list of numbers.')
    y = scan(x)
    rows = []
    for d, vals in zip(x, y.tolist()):
        row = dict(zip(FIELDS, vals))
        row.update(distanceA=d, gapHa=vals[3]-vals[2],
                   internalStable=vals[4] >= 0., externalStable=vals[5] >= 0.,
                   marginal=min(abs(vals[4]), abs(vals[5])) < 1e-7)
        rows.append(row)
    lowest = min(rows, key=lambda a:a['energyHa'])
    unstable = sum(not r['externalStable'] for r in rows)
    warnings = []
    if unstable:
        warnings.append(f'{unstable} point(s) unstable to spin symmetry breaking. These energies follow the restricted branch.')
    if any(r['marginal'] for r in rows):
        warnings.append('Near-zero orbital curvature. The stability sign is sensitive to rounding.')
    return dict(format='aether.symmetric-scan.v1', kind='symmetricScan', engine=ENGINE,
                summary=f"H₂ · {len(rows)} points · lowest sampled energy {lowest['energyHa']:.10f} Ha at {lowest['distanceA']:.6g} Å",
                warnings=warnings, rows=rows)


def _pyscf_reference(distances_a):
    """Independent RHF, analytical gradients and internal/external stability."""
    from pyscf import gto, scf
    values = []
    molecule = gto.M(atom='H 0 0 0; H 0 0 1', unit='Angstrom', basis='sto-3g', verbose=0)
    for d in distances_a:
        molecule.set_geom_(np.array([[0., 0., 0.], [0., 0., d]]), unit='Angstrom')
        mf = scf.RHF(molecule)
        mf.chkfile = None  # avoid timing disk-based checkpoint updates
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-10
        mf.init_guess = '1e'
        mf.kernel()
        if not mf.converged:
            raise ArithmeticError('Independent RHF did not converge.')
        gradient = mf.nuc_grad_method().kernel()[1, 2]/BOHR_A
        _, _, internal, external = mf.stability(internal=True, external=True, return_status=True)
        values.append([mf.e_tot, gradient, *mf.mo_energy, float(internal), float(external)])
    return np.asarray(values)


def benchmark(points=101, repeats=3):
    """Single-thread steady state, no timing of imports or serializer on either side."""
    import pyscf
    if type(points) is not int or type(repeats) is not int or not (2 <= points <= 10000 and 1 <= repeats <= 10):
        raise ValueError('Choose 2–10000 distances and 1–10 repeats.')
    x = np.linspace(.4, 3., points)
    times = {'aether':[], 'pyscf':[]}
    result = {}
    with pyscf.lib.with_omp_threads(1):
        for fn in (scan, _pyscf_reference):
            fn(x[:2])
        for k in range(repeats):
            tasks = [('aether',scan), ('pyscf',_pyscf_reference)]
            for name, fn in tasks[::(-1 if k%2 else 1)]:
                t = perf_counter()
                result[name] = fn(x)
                times[name].append(perf_counter()-t)
    a, b = result['aether'], result['pyscf']
    errors = dict(zip(FIELDS[:4],np.max(np.abs(a[:,:4]-b[:,:4]),axis=0).tolist()))
    matches = np.all((a[:,4:] >= 0) == b[:,4:],axis=1)
    return dict(points=points, repeats=repeats, distancesA=[.4,3.], seconds=times,
                pyscfVersion=pyscf.__version__, maxAbsoluteErrors=errors,
                stabilityAgreements=int(matches.sum()), disagreementsA=x[~matches].tolist(),
                ratioMedian=float(np.median(times['pyscf'])/np.median(times['aether'])))


if __name__ == '__main__':
    import json
    print(json.dumps(benchmark(), indent=2))

