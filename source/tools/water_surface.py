"""Generate a permutation-symmetric water potential using ab initio energies only."""
from pathlib import Path
import argparse, json, time, os
import numpy as np
from scipy.linalg import qr
from scipy.stats import qmc


def powers(degree):
    return [(i,j,n-i-j) for n in range(degree+1) for i in range(n+1)
            for j in range(min(i,n-i)+1)]


def features(x,degree):
    a,b,c=x.T
    return np.stack([.5*(a**i*b**j+a**j*b**i)*c**k for i,j,k in powers(degree)],axis=1)


def points():
    # Fix the design before calculating any spectra. The independent test points
    # come from a different scrambled digital net.
    x=2*qmc.Sobol(3,seed=621).random_base2(13)-1
    x=x[np.sum(x*x,axis=1)<1.18**2]
    x[:,0:2]=np.sort(x[:,0:2],axis=1)
    w=1/(1.+np.sum(x*x,axis=1)*4)**2
    f=features(x,8)*w[:,None]
    _,_,perm=qr((f/np.linalg.norm(f,axis=0)).T,pivoting=True,mode='economic')
    test=qmc.Sobol(3,seed=3981).random_base2(5)[:24]*1.2-.6
    extra=qmc.Sobol(3,seed=2060).random_base2(6)*1.22-.61
    return np.vstack(([0,0,0],x[perm[:len(powers(8))]],extra,test))


def coordinates(x):
    return np.r_[.96-np.log1p(-.4*x[:2])/2.1,np.deg2rad(104.5)+.6*x[2]]


def compute(index):
    from pyscf import scf,mp,cc,gto,lib
    import pyscf
    lib.num_threads(1)
    path=out/f'{index:03}.json'
    x=grid[index]
    if path.exists() and ('mp5' in json.loads(path.read_text()))==bool(args.refine) and np.array_equal(json.loads(path.read_text())['x'],x):return
    start=time.perf_counter()
    a,b,t=coordinates(x)
    atoms=[('O',(0,0,0)),('H',(0,0,a)),('H',(b*np.sin(t),0,b*np.cos(t)))]
    r=dict(x=x.tolist(),index=index,coordinates=[a,b,t],pyscf=pyscf.__version__)
    if args.refine:
        base=json.loads((args.refine/path.name).read_text())
        if not np.array_equal(x,base["x"]):raise ValueError('Mismatched geometry')
        r.update(ccsd=base['ccsd'],triples=base['triples'])
    for tag in (['T','Q','5'] if args.refine else ['T','Q']):
        basis='cc-pv'+tag.lower()+'z'
        m=gto.M(atom=atoms,basis=basis,unit='Angstrom',verbose=0,max_memory=925)
        mf=scf.RHF(m).density_fit(auxbasis='cc-pv5z-jkfit' if args.refine else 'def2-universal-jkfit')
        mf.chkfile=None
        mf.conv_tol=1.e-12
        mf.kernel()
        if not mf.converged:raise ValueError('SCF did not converge')
        p=mp.MP2(mf,frozen=1).density_fit(auxbasis='cc-pv5z-ri' if args.refine else 'cc-pvqz-ri')
        p.kernel(with_t2=False)
        r['hf'+tag]=float(mf.e_tot)
        r['mp'+tag]=float(p.e_corr)
    if not args.refine:
        m=gto.M(atom=atoms,basis='cc-pvtz',verbose=0,max_memory=925)
        mf=scf.RHF(m)
        mf.chkfile=None
        mf.conv_tol=1.e-12
        mf.kernel()
        if not mf.converged:raise ValueError('No RHF convergence')
        corr=cc.CCSD(mf,frozen=1)
        corr.conv_tol=1.e-10
        corr.conv_tol_normt=1.e-8
        ints=corr.ao2mo()
        corr.kernel(eris=ints)
        if not corr.converged:raise ValueError('No CCSD convergence')
        r.update(ccsd=float(corr.e_tot),triples=float(corr.ccsd_t(eris=ints)),seconds=time.perf_counter()-start)
    r['seconds']=time.perf_counter()-start
    if not np.isfinite(list(v for v in r.values() if type(v)==float)).all():raise ValueError('nonfinite energy')
    tmp=path.with_suffix('.partial')
    tmp.write_text(json.dumps(r,allow_nan=False))
    tmp.replace(path)
    print(index,round(r['seconds'],2),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('folder',type=Path)
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--refine',type=Path,help='Reuse the CCSD(T) triple-zeta data from this folder, refine the MP2 series into a new one')
    args=ap.parse_args()
    if args.refine and args.refine.resolve()==args.folder.resolve():raise ValueError('Choose a fresh output directory')
    out=args.folder
    out.mkdir(exist_ok=True,parents=True)
    grid=points()
    print(len(grid),'geometries',flush=True)
    if args.workers==1:
        for i in range(len(grid)):compute(i)
    else:
        import multiprocessing as mp
        if os.name!='posix':raise ValueError('Use one worker or run on Linux')
        with mp.get_context('fork').Pool(args.workers) as pool:
            list(pool.imap_unordered(compute,range(len(grid))))
