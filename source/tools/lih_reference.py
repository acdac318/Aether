"""Fresh, isolated PySCF total-energy curves and harmonic checks for 7LiH."""
import argparse
import json
import math
import os
from pathlib import Path
import time

for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'

import numpy as np
from numpy.polynomial import Polynomial
import scipy
from scipy import constants as C
from scipy.optimize import minimize_scalar
import pyscf
from pyscf import gto, scf, fci, mcscf, lib

MASSES = [7.0160034366, 1.00782503223]
MODELS = [('sto-3g', 'CAS(2,2)'), ('sto-3g', 'FCI'), ('sto-3g', 'valence'),
          ('cc-pvdz', 'valence')]
LIMITS = dict(minimumA=1e-5, harmonicCm1=0.1, energyHa=1e-8)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def point(r, basis, model):
    mol = gto.M(atom=[('Li', (0., 0., 0.)), ('H', (0., 0., r))],
                unit='Angstrom', basis=basis, spin=0, charge=0, verbose=0, max_memory=1024)
    mf = scf.RHF(mol)
    mf.conv_tol = 1.e-12
    mf.conv_tol_grad = 1.e-9
    mf.chkfile = None
    mf.kernel()
    require(mf.converged and np.isfinite(mf.e_tot), f'RHF failed at {r}')
    n, m = {'FCI': (mol.nao, 4), 'valence': (mol.nao - 1, 2), 'CAS(2,2)': (2, 2)}[model]
    cas = mcscf.CASCI(mf, n, m)
    cas.fcisolver = fci.direct_spin0.FCI(mol)
    cas.fcisolver.max_cycle = 100
    cas.fcisolver.conv_tol = 1.e-13
    cas.fcisolver.max_space = 30
    cas.canonicalization = False
    cas.kernel()
    require(cas.converged and cas.fcisolver.converged and np.isfinite(cas.e_tot)
            and cas.e_tot <= mf.e_tot + 1.e-10, f'Singlet CI failed at {r}')
    return dict(rA=float(r), energyHa=float(cas.e_tot), rhfHa=float(mf.e_tot),
                activeOrbitals=n, activeElectrons=m, ncore=cas.ncore)


def spacing(curvature):
    require(np.isfinite(curvature) and curvature > 0, 'Nonpositive curvature')
    mu = math.prod(MASSES) / sum(MASSES) * C.atomic_mass
    k = curvature * C.physical_constants['Hartree energy'][0] / 1.e-20
    return math.sqrt(k / mu) / (2 * math.pi * C.c * 100)


def bracket(energies):
    a = np.asarray(energies)
    i = int(a.argmin())
    require(np.isfinite(a).all() and 0 < i < len(a) - 1
            and np.all(np.diff(a[:i + 1]) < 0) and np.all(np.diff(a[i:]) > 0),
            'Missing or ambiguous minimum in scan')
    return i


def fit(run, r0, h, offset):
    center = r0 + offset * h
    u = np.arange(-3, 4, dtype=float)
    values = np.array([run(center + h * x) for x in u])
    bracket(values)
    poly = Polynomial.fit(u, values - values.min(), 5).convert()
    roots = [z.real for z in poly.deriv().roots() if abs(z.imag) < 1.e-7 and abs(z.real) < 3.]
    require(len(roots) == 1 and abs(roots[0]) < 0.6, 'Ambiguous fit or misplaced minimum')
    x = float(roots[0])
    curvature = float(poly.deriv(2)(x) / h**2)
    return dict(centerA=center, stepA=h, minimumA=center + x * h,
                energyHa=float(poly(x) + values.min()), curvatureHaA2=curvature,
                harmonicCm1=spacing(curvature), residualHa=float(np.max(abs(poly(u) + values.min() - values))))


def compute(basis, model):
    start = time.perf_counter()
    traces = {}
    def run(r):
        row = point(float(r), basis, model)
        traces.setdefault(phase, []).append(row)
        return row['energyHa']
    phase = 'coarse'
    grid = np.linspace(1.10, 2.30, 9)
    i = bracket([run(r) for r in grid])
    bounds = grid[i - 1], grid[i + 1]
    phase = 'search'
    sol = minimize_scalar(run, method='bounded', bounds=bounds, options={'xatol': 1.e-6})
    require(sol.success and bounds[0] + .04 < sol.x < bounds[1] - .04,
            'Search failed or too close to the edge of the bracket')
    phase = 'coarseFit'
    first = fit(run, sol.x, .012, .15)
    phase = 'fineFit'
    final = fit(run, sol.x, .006, -.2)
    phase = 'stencil'
    h = .003
    a, b, e, c, d = [run(final['minimumA'] + j * h) for j in range(-2, 3)]
    require(min(a, d) > max(b, c) and min(b, c) > e, 'Failed direct minimum check')
    check = spacing((16 * ((b - e) + (c - e)) - ((a - e) + (d - e))) / (12 * h**2))
    changes = dict(minimumA=max(abs(final['minimumA'] - x) for x in (first['minimumA'], sol.x)),
                   harmonicCm1=max(abs(final['harmonicCm1'] - x) for x in (first['harmonicCm1'], check)),
                   energyHa=max(abs(e - final['energyHa']), first['residualHa'], final['residualHa']))
    require(all(v < LIMITS[k] for k, v in changes.items()), f'Mesh unresolved {changes}')
    return dict(basis=basis, method=model, minimumA=final['minimumA'], energyHa=e,
                harmonicCm1=final['harmonicCm1'], fit=[first, final], directCm1=check,
                maxChanges=changes, localNumericalChecks='passed', physicalAccuracy='unresolved',
                seconds=time.perf_counter() - start, samples=traces)


def compare():
    lib.num_threads(1)
    results = [compute(*pair) for pair in MODELS]
    reference = dict(url='https://webbook.nist.gov/cgi/cbook.cgi?ID=C7580678&Mask=1E9F',
                     state='7LiH X 1Sigma+', minimumA=1.5957, harmonicCm1=1405.65)
    for row in results:
        row['calculatedMinusExperiment'] = {k: row[k] - reference[k] for k in ('minimumA', 'harmonicCm1')}
    return dict(system='7LiH', isotopeMassesU=MASSES, reference=reference, limits=LIMITS,
                pyscf=pyscf.__version__, scipy=scipy.__version__, numpy=np.__version__, results=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = compare()
    payload = json.dumps(data, allow_nan=False, indent=2)
    if args.output:
        args.output.write_text(payload + '\n', encoding='utf-8')
        for result in data['results']:
            print({k: v for k, v in result.items() if k not in ('samples', 'fit')})
    else:
        print(payload)
