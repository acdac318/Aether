"""Reproducible synthetic density benchmark. No SCF or engine speed claim."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name] = '1'

import argparse
import json
from pathlib import Path
import statistics
import sys
from time import perf_counter

import numpy as np
import pyscf
from pyscf import gto, lib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
from orca_density import occupied, Densities


def benchmark(points=4096, repeats=7):
    lib.num_threads(1)
    rng = np.random.default_rng(9703)
    start = perf_counter()
    mol = gto.M(atom='O 0 0 0; H .757 0 .586; H -.757 0 .586; O 0 0 3; H .75 0 3.586; H -.75 0 3.586',
                basis='aug-cc-pvtz', verbose=0)
    n = mol.nao_nr()
    occ = mol.nelectron//2
    chol = np.linalg.cholesky(mol.intor_symmetric('int1e_ovlp'))
    def coeff(size):
        q,_ = np.linalg.qr(rng.normal(size=(n,size)))
        return np.linalg.solve(chol.T,q)
    ref = occupied(mol,coeff(occ),charge=0,multiplicity=1)
    targets = {key:occupied(mol,coeff(occ+1),coeff(occ),charge=-1,multiplicity=2)
               for key in ('one','two')}
    preparation = perf_counter()-start
    xyz = rng.normal(size=(points,3))*1.6
    start = perf_counter()
    dm = []
    for w in targets.values():
        a,b = w.alpha@w.alpha.T,w.beta@w.beta.T
        dm.extend((a+b-2*(ref.alpha@ref.alpha.T), a-b))
    prep_dm = perf_counter()-start
    start = perf_counter()
    batch = Densities(ref,targets)
    prep_occ = perf_counter()-start
    def project(ao,matrix):
        return np.einsum('gi,gi->g',ao@matrix,ao)
    def dense(ao):
        return np.column_stack([project(ao,x) for x in dm]).reshape(points,2,2)
    def ao_values():
        return mol.eval_gto('GTOval_sph',xyz)
    def separate():
        return np.column_stack([project(ao_values(),x) for x in dm]).reshape(points,2,2)
    ao = ao_values()
    def occupied_reference():
        values = ao @ batch.coeff
        rho = [np.einsum('gi,gi->g',x,x) for x in np.split(values,[occ,2*occ+1,3*occ+1,4*occ+2],axis=1)]
        r,a,b,c,d = rho
        result = np.column_stack([a+b-2*r,a-b,c+d-2*r,c-d]).reshape(points,2,2)
        if not np.isfinite(result).all():
            raise ArithmeticError('Non-finite reference')
        return result
    cases = dict(matrix=lambda:dense(ao),occupied=lambda:batch.evaluate(ao),
                 sharedOccupiedReference=occupied_reference,
                 separateAO=separate,sharedAO=lambda:dense(ao_values()),
                 sharedAOOccupied=lambda:batch.evaluate(ao_values()))
    expected = dense(ao)
    times = {k:[] for k in cases}
    delta = {k:0. for k in cases}
    for i in range(-1,repeats):
        keys = list(cases)
        for k in keys[::(-1)**(i+2)]:
            begin = perf_counter()
            actual = cases[k]()
            elapsed = perf_counter()-begin
            if i >= 0:
                times[k].append(elapsed)
            np.testing.assert_allclose(actual,expected,atol=5e-12,rtol=0.)
            delta[k] = max(delta[k],float(np.max(abs(actual-expected))))
    m = {k:statistics.median(t) for k,t in times.items()}
    return dict(scope='Synthetic S-orthonormal water-dimer determinants. No SCF, grid construction or partition.',
                basis=mol.basis, aos=n, points=points, threads=lib.num_threads(), repeats=repeats,
                versions=dict(python=sys.version.split()[0],pyscf=pyscf.__version__,numpy=np.__version__),
                syntheticPreparationSeconds=preparation, matrixAssemblySeconds=prep_dm,
                validatedPackingSeconds=prep_occ, rawSeconds=times, medianSeconds=m,
                pairedMedianSpeedup={k:statistics.median(x/y for x,y in zip(times[k],times['occupied']))
                                     for k in ('matrix','sharedOccupiedReference')},
                maxAbsDeltaByMethod=delta,
                speedup=dict(densityOnly=m['matrix']/m['occupied'],
                             versusSharedOccupied=m['sharedOccupiedReference']/m['occupied'],
                             includingAOVersusSeparate=m['separateAO']/m['sharedAOOccupied'],
                             includingAOVersusShared=m['sharedAO']/m['sharedAOOccupied']))


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--points',type=int,default=4096)
    ap.add_argument('--repeats',type=int,default=7)
    args=ap.parse_args()
    if min(args.points,args.repeats)<1:
        ap.error('Use positive point and repetition counts.')
    report=benchmark(args.points,args.repeats)
    if args.out:
        args.out.parent.mkdir(parents=True,exist_ok=True)
        args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({k:report[k] for k in ('aos','medianSeconds','maxAbsDeltaByMethod','speedup')}))
