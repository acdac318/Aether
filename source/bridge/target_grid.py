"""Cost-aware extrema on finite molecular and reciprocal grids."""
from pathlib import Path
import math
import time
import runpy
import numpy as np


def check(ok,why):
    if not ok: raise ValueError(why)


def scalar(v,a,b):
    return type(v) in (float,int) and a<=v<=b


def number(j,k,a,b):
    v=j.get(k)
    check(type(v) is int and a<=v<=b,'Check '+k)
    return v


def check_time(end):
    if time.perf_counter()>end:raise TimeoutError('Planning deadline reached')


def sample_curve(grid,curvature,limit,tol,evaluate,deadline,cost=None):
    """Branch and bound of a finite minimum. The callback sees only selected indices."""
    count=len(grid)
    y=np.full(count,np.nan)
    history=[]
    indices=[]
    costs=np.ones(count) if cost is None else np.asarray(cost,dtype=float)
    check(costs.shape==(count,) and np.all(np.isfinite(costs)) and np.all(costs>0),'Invalid marginal costs')
    def add(i):
        check_time(deadline)
        y[i]=evaluate(int(i))
        check(math.isfinite(y[i]),'Non-finite energy')
        indices.append(int(i))
    add(0);add(count-1)
    possible=True
    while True:
        valid=np.flatnonzero(np.isfinite(y))
        a=valid[:-1]
        x=grid[valid]
        slopes=np.diff(y[valid])/np.diff(x)
        if len(slopes)>1 and np.any(abs(np.diff(slopes))>.5*curvature*(x[2:]-x[:-2])+1.e-9):
            possible=False
        best=float(np.nanmin(y))
        remaining=np.flatnonzero(np.isnan(y))
        if not len(remaining):
            lower=best
        elif possible:
            # At any unevaluated node, linear interpolation can overestimate
            # the energy by at most M (x-a)(b-x) / 2.
            left=np.searchsorted(valid,remaining)-1
            r=grid[remaining]-x[left]
            bound=y[a[left]]+r*slopes[left]-.5*curvature*r*(x[left+1]-grid[remaining])
            bound-=1e-12*(1+np.abs(bound))
            lower=min(best,float(bound.min()))
        else:lower=None
        history.append(dict(points=len(indices),upper=best,lower=lower))
        if len(indices)>=limit or (lower is not None and best-lower<=tol):break
        if possible:
            score=(best-bound-tol)/costs[remaining]
            ix=remaining[score.argmax()]
        else:ix=remaining[costs[remaining].argmin()]
        add(ix)
    return dict(order=indices,energy=[float(y[i]) for i in indices],history=history,consistent=possible,
                cost=float(costs[indices].sum()),argmin=int(np.nanargmin(y)))


def curve(j,deadline,reference_only=False):
    n=number(j,'count',3,2049)
    check(j['maxPoints']>=2 and scalar(j['curvatureEVPerA2'],0.,1e8),'Need endpoints and a curvature bound')
    check(scalar(j['startA'],.1,100) and scalar(j['endA'],j['startA']+.001,120),'Check scan limits')
    xx=np.linspace(j['startA'],j['endA'],n)
    engine='Recorded molecular scan'
    if 'energiesEV' in j:
        data=j['energiesEV']
        check(len(data)==n and all(scalar(v,-1e9,1e9) for v in data),'Invalid grid energies')
        check(not set(j).intersection({'atoms','bond','method','basis','charge'}),'Choose either archive or live inputs')
        def evaluate(i):return data[i]
    else:
        import pyscf
        from pyscf import scf,gto,dft,lib
        atoms=j['atoms']
        check(2<=len(atoms)<=48 and all(isinstance(a,dict) and set(a)=={'el','x','y','z'}
            and type(a['el']) is str and a['el'].isascii() and a['el'].isalpha() and len(a['el'])<=2 and
            all(scalar(a[k],-200,200) for k in 'xyz') for a in atoms),'Check molecule')
        pair=j['bond']
        check(type(pair) is list and len(pair)==2 and len(set(pair))==2 and all(type(i) is int and 1<=i<=len(atoms) for i in pair),'Use two distinct one-based atom numbers')
        first,moving=[i-1 for i in pair]
        geom=np.asarray([[a[k] for k in 'xyz'] for a in atoms],float)
        u=geom[moving]-geom[first]
        check(np.linalg.norm(u)>1.e-6,'Zero-length bond')
        u/=np.linalg.norm(u)
        check(j['method'] in ('RHF','PBE','B3LYP','PBE0'),'Unsupported SCF model')
        basis=j['basis']
        check(isinstance(basis,str) and 1<=len(basis)<=64 and all(c.isascii() and (c.isalnum() or c in '-*+(),_') for c in basis),'Use a named PySCF basis')
        check(gto.basis._format_basis_name(basis) in gto.basis.ALIAS,'Use a built-in molecular basis')
        charge=number(j,'charge',-12,12)
        engine=f"PySCF {pyscf.__version__} · {j['method']}/{basis}"
        if j['method']!='RHF':
            grid_kernel=runpy.run_path(str(Path(__file__).with_name('aether_scf.py')))['grid_kernel']
        mol=None
        def evaluate(i):
            nonlocal mol
            check_time(deadline)
            geom[moving]=geom[first]+u*xx[i]
            with lib.with_omp_threads(j['cores']):
                if mol is None:
                    mol=gto.M(atom=[(a['el'],r) for a,r in zip(atoms,geom)],basis=basis,unit='Angstrom',
                              verbose=0,spin=0,charge=charge,max_memory=j['memoryMB'])
                else:
                    mol.set_geom_(geom,unit='Angstrom',inplace=True)
                check(0<mol.nelectron<=2*mol.nao and mol.nao<=650,'Check electron count and basis size')
                mf=scf.RHF(mol) if j['method']=='RHF' else dft.RKS(mol,xc=j['method'])
                mf.chkfile=None  # Only the converged energy leaves this node.
                mf.conv_tol=1.e-10
                mf.max_cycle=100
                mf.callback=lambda _: check_time(deadline)
                e=mf.kernel() if j['method']=='RHF' else grid_kernel(mf)
                check(mf.converged and np.isfinite(e),f'SCF failed at node {i}')
                return float(e)*27.211386245988
    start=time.perf_counter()
    if reference_only:
        values=[evaluate(i) for i in range(n)]
        return dict(estimateEV=min(values),seconds=time.perf_counter()-start,energiesEV=values,
                    maxDiscreteCurvature=float(np.max(abs(np.diff(values,2))))/(xx[1]-xx[0])**2)
    result=sample_curve(xx,j['curvatureEVPerA2'],j['maxPoints'],j['toleranceEV'],evaluate,deadline,j.get('costs'))
    t=time.perf_counter()-start
    selected=dict(zip(result['order'],result['energy']))
    values=[selected.get(i) for i in range(n)]
    upper=result['history'][-1]['upper'];lower=result['history'][-1]['lower']
    audit=None
    warnings=['One-dimensional rigid scan. Only the second atom moves. A user-supplied curvature bound is conditional.',
              'Grid accuracy does not establish basis, state continuity, geometry or physical accuracy.']
    if 'energiesEV' in j:warnings.append('Archive replay. No electronic calls.')
    if j['audit']:
        audit_start=time.perf_counter()
        for i in range(n):
            if values[i] is None:values[i]=evaluate(i)
        observed=float(np.max(abs(np.diff(values,2))))/(xx[1]-xx[0])**2
        audit=dict(gridMinEV=min(values),absoluteErrorEV=upper-min(values),additionalPoints=n-len(selected),
                   maxDiscreteCurvature=float(observed),agrees=upper-min(values)<=j['toleranceEV'],seconds=time.perf_counter()-audit_start)
        result['consistent'] = bool(result['consistent'] and observed<=j['curvatureEVPerA2']+1e-7)
        audit['verifiedEnvelope']=bool(result['consistent'])
        audit['energiesEV']=values
    if not result['consistent']:
        for row in result['history']:
            if row['points']<n: row['lower']=None
        warnings.append('Curvature assumption violated. Do not rely on the sparse estimate.')
    status='all-points' if n==len(selected) else 'conditional' if lower is not None and upper-lower<=j['toleranceEV'] and result['consistent'] else 'unresolved'
    if audit and not audit['agrees']:status='unresolved'
    return result['history'],status,n,engine,warnings,dict(estimateEV=upper,bestDistanceA=float(xx[result['argmin']]),
        selected=result['order'],selectedEV=result['energy'],audit=audit,selectionSeconds=t,estimatedCost=result['cost'],
        forecastElectronicCalls=0 if 'energiesEV' in j else len(selected),
        actualElectronicCalls=0 if 'energiesEV' in j else n if audit else len(selected))

def _reduced_mesh(mesh, R, H):
    """Prove discrete reflections directly from the supplied coefficient table.

    A single-axis mirror can be folded independently. If simultaneous inversion
    is all that survives, fold just one axis of the remaining domain.
    """
    lookup={tuple(r):i for i,r in enumerate(R)}
    def invariant(sign):
        indices=[lookup.get(tuple(r)) for r in R*sign]
        if None in indices:return False
        # H(s*k)=H(k) or H(s*k)=conj(H(k)). Both preserve the ordered
        # eigenvalues of the Hermitian part. Never round a nearly-real input.
        if np.array_equal(H[indices],H):return True
        opposite=[lookup.get(tuple(r)) for r in -R*sign]
        return None not in opposite and np.array_equal(H[opposite],H.conj())
    size=mesh.copy()
    folded=[]
    for axis,n in enumerate(mesh):
        if n<3:continue
        sign=np.ones(3,int);sign[axis]=-1
        if invariant(sign):
            size[axis]=n//2+1;folded.append(axis)
    if invariant(-1):
        possible=[i for i in range(3) if i not in folded and mesh[i]>2]
        if possible:
            axis=max(possible,key=lambda i:mesh[i]/(mesh[i]//2+1))
            size[axis]=mesh[axis]//2+1;folded.append(axis)
    return size,folded


def crystal(j,deadline,reference_only=False):
    mesh=j['mesh']
    check(type(mesh) is list and len(mesh)==3 and all(type(n) is int and 1<=n<=4096 for n in mesh),'Use a 3-axis mesh')
    N=math.prod(mesh)
    mesh=np.array(mesh)
    if 'hrText' in j:
        check(not set(j).intersection({'hoppingEV','gapEV'}),'Select a single Hamiltonian')
        R,H=runpy.run_path(str(Path(__file__).with_name('solid_properties.py')))['_hr'](j['hrText'])
        engine='Wannier90 · discrete grid'
    else:
        t=j['hoppingEV']
        check(len(t)==3 and all(scalar(v,-100,100) for v in t) and scalar(j['gapEV'],-100,100),'Check example crystal parameters')
        R=np.r_[np.zeros((1,3)),np.eye(3),-np.eye(3)]
        # Two uncoupled valence and conduction bands with distinct extrema.
        H=np.array([np.diag([-j['gapEV']/2,j['gapEV']/2])]+[np.diag([a,.8*a]) for a in list(t)*2],complex)
        engine='Two-band lattice model'
    dim=H.shape[-1]
    edge=number(j,'occupied',1,dim-1)
    # Spectral norms give the tight coefficient bound for Weyl's inequality.
    norm=np.linalg.norm(H,ord=2,axis=(1,2))
    lipschitz=2*np.pi*(norm@abs(R))
    remainder=2*np.pi**2*(abs(R).T@(norm[:,None]*abs(R)))
    memory=j['memoryMB']*1024**2
    batch=min(2048,max(1,int(memory/(160*(len(R)+dim**2)))))
    def solve(idx,bound):
        out=[]
        for start in range(0,len(idx),batch):
            check_time(deadline)
            x=idx[start:start+batch]/mesh
            phase=np.exp(2j*np.pi*(x@R.T))
            m=(phase@H.reshape(len(R),-1)).reshape(-1,dim,dim)
            m=(m+m.conj().transpose(0,2,1))*.5
            E=np.linalg.eigvalsh(m)[:,edge-1:edge+1]
            if bound:
                # Taylor's remainder bounded over each box without assuming a band ordering inside.
                linear=np.zeros((len(x),3))
                for i in range(3):
                    if mesh[i]>1:
                        diff=(phase@(H*(2j*np.pi*R[:,i,None,None])).reshape(len(R),-1))
                        linear[:,i]=np.linalg.norm(diff,axis=1)
                E=np.column_stack([E,linear])
            out.append(E)
        return np.vstack(out)
    def reference():
        check(N<=2_000_000 and N*dim*dim*len(R)<=300_000_000,'Reduce audit grid or disable exhaustive audit')
        t0=time.perf_counter();a=-np.inf;b=np.inf
        for start in range(0,N,batch):
            idx=np.stack(np.unravel_index(np.arange(start,min(start+batch,N)),mesh),axis=1)
            u,w=solve(idx,None).T
            a=max(a,float(u.max()));b=min(b,float(w.min()))
        return dict(estimateEV=b-a,seconds=time.perf_counter()-t0)
    if reference_only:return reference()
    # Disjoint integer boxes split at the widest weighted dimension. Cache repeated centers.
    reduced,folded=_reduced_mesh(mesh,R,H)
    lo=np.zeros((1,3),int);hi=reduced[None,:]-1
    v=-np.inf;c=np.inf;history=[];seen={};tol=j['toleranceEV']
    wall=time.perf_counter()
    vmax=-np.inf;cmin=np.inf
    while len(lo):
        mid=(lo+hi)//2
        flat=np.ravel_multi_index(mid.T,mesh)
        fresh=np.array([i for i,k in enumerate(flat) if k not in seen],dtype=int)
        if len(seen)+len(fresh)>j['maxPoints']:break
        if len(fresh):seen.update(zip(flat[fresh],solve(mid[fresh],True)))
        data=np.array([seen[k] for k in flat])
        val,cond=data[:,:2].T
        w=(hi-mid)/mesh
        linear=np.sum(w*data[:,2:],axis=1)
        # Sum_R ||H_R|| (2π R·δ)²/2 using a single precomputed 3×3 form.
        rad=np.minimum(w@lipschitz,linear+np.sum((w@remainder)*w,axis=1))
        rad=np.where(rad>0,rad+1e-11*(1+norm.sum()),0.)
        if val.max()>v:v=float(val.max());vk=mid[val.argmax()].tolist()
        if cond.min()<c:c=float(cond.min());ck=mid[cond.argmin()].tolist()
        av=val+rad;bc=cond-rad
        # Previously pruned boxes still bound the global gap.
        top=max(v,vmax,float(av.max()))
        bottom=min(c,cmin,float(bc.min()))
        upper=c-v
        history.append(dict(points=len(seen),lower=bottom-top,upper=upper))
        if upper-(bottom-top)<=tol:break
        keep=((av>v+tol/2)|(bc<c-tol/2))&(hi!=lo).any(axis=1)
        if (~keep).any():
            vmax=max(vmax,float(av[~keep].max()));cmin=min(cmin,float(bc[~keep].min()))
        if not keep.any() or 2*int(keep.sum())>j['maxPoints']:break
        lo,hi,mid=lo[keep],hi[keep],mid[keep]
        axis=np.where(hi>lo,(hi-lo)*(lipschitz/mesh),-1.).argmax(axis=1)
        sel=(np.arange(len(axis)),axis)
        right=lo.copy();left=hi.copy()
        right[sel]=mid[sel]+1;left[sel]=mid[sel]
        lo=np.vstack([lo,right]);hi=np.vstack([left,hi])
    seconds=time.perf_counter()-wall
    gap=history[-1]
    status='bounded' if gap['upper']-gap['lower']<=tol else 'unresolved'
    audit=None
    if j['audit']:
        full=reference()
        b=full['estimateEV']
        audit=dict(gridGapEV=b,absoluteErrorEV=abs(gap['upper']-b),additionalPoints=N,
                   agrees=abs(gap['upper']-b)<=tol+1e-12,seconds=full['seconds'])
        check(gap['lower']-1e-10<=b<=gap['upper']+1e-10,'Full mesh outside reported interval')
        if not audit['agrees']:status='unresolved'
    warnings=['Signed indirect gap on the specified finite mesh. Bounds apply to this Fourier Hamiltonian in exact arithmetic.',
              'The mesh, truncation of real-space hoppings, electronic theory and floating-point roundoff require independent checks.']
    return history,status,N,engine,warnings,dict(estimateEV=gap['upper'],vbmIndex=vk,cbmIndex=ck,
              selectionSeconds=seconds,audit=audit,foldedAxes=folded,searchDomain=int(np.prod(reduced)))


def calculate(job):
    start=time.perf_counter()
    j=dict(cores=1,memoryMB=1024,maxSeconds=300,audit=False)
    j.update(job)
    common=set('kind task toleranceEV maxPoints audit cores memoryMB maxSeconds'.split())
    extras={'minimum':'startA endA count curvatureEVPerA2 atoms bond charge method basis energiesEV costs',
            'gap':'mesh occupied hrText hoppingEV gapEV diamondAO'}
    check(j['kind']=='targetGrid' and j['task'] in extras and set(j)<=common|set(extras[j['task']].split()),'Unexpected input')
    check(type(j['audit']) is bool and scalar(j['toleranceEV'],1e-12,1000),'Set a positive tolerance and a boolean audit flag')
    number(j,'maxPoints',1,200000);number(j,'cores',1,32);number(j,'memoryMB',256,65536)
    stop=start+number(j,'maxSeconds',1,2**53-1)
    solver=crystal if j['task']=='gap' else curve
    if 'diamondAO' in j:
        solver=runpy.run_path(str(Path(__file__).with_name('diamond_bands.py')))['search']
    history,status,n,engine,warnings,info=solver(j,stop)
    last=history[-1]
    subset=history[::max(1,len(history)//160)]
    if subset[-1]!=last:subset.append(last)
    series=[dict(label='Upper',values=[h['upper'] for h in subset])]
    if all(h['lower'] is not None for h in subset):series.append(dict(label='Lower',values=[h['lower'] for h in subset]))
    result=dict(kind='targetGrid',format='aether.target-grid.v1',settings=j,engine=engine,warnings=warnings,
                converged=status!='unresolved',physicalConvergence='unresolved',scope=status,
                summary=f"{last['points']:,} / {n:,} · {status} · {last['upper']:.8f} eV",
                sampled=last['points'],total=n,lowerEV=last['lower'],upperEV=last['upper'],elapsedSeconds=time.perf_counter()-start,
                table=dict(columns=['Points','Lower (eV)','Upper (eV)'],rows=[[h['points'],h['lower'],h['upper']] for h in subset]),
                chart=dict(x=[h['points'] for h in subset],xLabel='Points',yLabel='eV',series=series),**info)
    if 'diamondAO' in j:
        path=result.pop('pathEV')
        result['chart']=dict(x=[p[0] for p in path],xLabel='Γ → X',yLabel='E − VBM (eV)',
                             series=[dict(label=name,values=[r[i] for r in path]) for i,name in [(1,'VB'),(2,'CB')]])
        result['table']=dict(columns=['Γ → X','VB (eV)','CB (eV)'],rows=path)
    return result

