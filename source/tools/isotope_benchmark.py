"""J=0 H2/D2 fundamentals from an all-electron Born–Oppenheimer curve.
Run python -I -B tools/isotope_benchmark.py --output work/isotope-benchmark.json.
Local PySCF and SciPy only. Experimental values enter only after diagonalization.
"""
import argparse
import json
import os
from pathlib import Path
from time import perf_counter

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy import __version__ as scipy_version
from scipy.constants import physical_constants as constants
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh
from runpy import run_path
band_levels=run_path(str(Path(__file__).resolve().parents[1]/"bridge/radial_levels.py"))["band_levels"]
from pyscf import ao2mo, fci, gto, lib, __version__ as pyscf_version

lib.num_threads(1)
CM=constants['hartree-inverse meter relationship'][0]/100
REFERENCE={'H2':(4161.16632,.00018),'D2':(2993.61713,.00017)}
REDUCED={'H2':constants['proton-electron mass ratio'][0]/2,
         'D2':constants['deuteron-electron mass ratio'][0]/2}


def point(r,basis,cross_check=False):
    """Direct projection of one alpha and one beta electron onto singlet pairs."""
    mol=gto.M(atom=[('H',(0.,0.,0.)),('H',(0.,0.,r))],unit='Bohr',basis=basis,verbose=0)
    overlap,c=eigh(mol.intor_symmetric('int1e_ovlp'))
    if min(overlap)<1e-10:
        raise ValueError('Linearly dependent AO basis')
    c=c/np.sqrt(overlap)
    h=c.T@(mol.intor_symmetric('int1e_kin')+mol.intor_symmetric('int1e_nuc'))@c
    n=len(h)
    eri=ao2mo.incore.full(mol.intor('int2e',aosym='s8'),c,compact=False).reshape((n,)*4)
    pair=eri.transpose(0,2,1,3).reshape(n*n,n*n).copy()
    pair+=np.kron(h,np.eye(n))+np.kron(np.eye(n),h)
    i,j=np.triu_indices(n)
    a,b=i*n+j,j*n+i
    scale=1/np.sqrt(2*(1+(i==j).astype(int)))
    singlet=2*(pair[np.ix_(a,a)]+pair[np.ix_(a,b)])*np.outer(scale,scale)
    e=float(eigh(singlet,eigvals_only=True,subset_by_index=(0,0))[0])
    difference=None
    if cross_check:
        # Use the PySCF determinant solver before adding classical repulsion.
        # Rotate to diagonal h to give the Davidson initial guess low energy.
        levels,u=eigh(h)
        transformed=ao2mo.incore.full(eri,u,compact=False).reshape(eri.shape)
        exact=fci.direct_spin1.kernel(np.diag(levels),transformed,n,(1,1),tol=1e-12,max_cycle=120)[0]
        difference=abs(e-float(exact))
        if difference>1e-9:
            raise ValueError('PySCF determinant check failed')
    return e+1/r,difference


def radial(r,v,mu,step):
    """Sixth-order central difference on u(R)=R psi(R). Dirichlet walls."""
    x=np.arange(r[0]+step,r[-1]-.5*step,step)
    e,w,residual,solver=band_levels(CubicSpline(r,v)(x),mu,step)
    edge=np.max(np.sum(w[(x<r[0]+.12)|(x>r[-1]-.12)]**2,axis=0))
    if edge>1e-9:
        raise ValueError('Extend the radial box')
    return dict(levelsHa=e.tolist(),intervalCm1=float((e[1]-e[0])*CM),boundaryProbability=float(edge),
                radialSolver=solver,residualHa=residual)


def run(basis):
    start=perf_counter()
    r=np.linspace(.4,4.4,161)
    values=[point(float(x),basis,i==40) for i,x in enumerate(r)]
    v=np.array([row[0] for row in values])
    isotopes={}
    for key,mu in REDUCED.items():
        prediction=radial(r,v,mu,.0025)
        coarse=radial(r,v,mu,.005)
        sparse=radial(r[::2],v[::2],mu,.0025)
        ref,unc=REFERENCE[key]
        y=prediction['intervalCm1']
        isotopes[key]=dict(**prediction,reducedMassElectron=mu,experimentalCm1=ref,
                          quotedUncertaintyCm1=unc,errorCm1=y-ref,
                          stepSensitivityCm1=abs(y-coarse['intervalCm1']),
                          curveSensitivityCm1=abs(y-sparse['intervalCm1']))
    return dict(basis=basis,seconds=perf_counter()-start,isotopes=isotopes,
                independentDeterminantCheckAt1p4BohrHa=values[40][1],
                radiusBohr=r.tolist(),potentialHa=v.tolist())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=dict(reference='https://doi.org/10.1103/PhysRevLett.110.193601',
                method='Two-electron singlet FCI, BO curve, bare nuclear masses, J=0 radial levels',
                pyscf=pyscf_version,scipy=scipy_version,runs=[])
    for basis in ('cc-pvdz','cc-pvtz'):
        data=run(basis)
        result['runs'].append(data)
        print(basis,data['seconds'],data['isotopes'],flush=True)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
