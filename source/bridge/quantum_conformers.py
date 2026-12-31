"""Local conformer search and paired nuclear-quantum re-ranking.

All positions in Angstrom on input. The proposal potential is used only for
screening. Rankings use complete calculations at the same fixed geometries.
"""
import math
from pathlib import Path
import re
import runpy
import time

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from scipy.constants import physical_constants, hbar

BOHR=physical_constants['Bohr radius'][0]*1e10
HA=physical_constants['Hartree energy'][0]
AMU=physical_constants['atomic mass constant'][0]


def require(ok,reason):
    if not ok:
        raise ValueError(reason)


def graph(elements,x,edges,sites,check):
    from pyscf.data import radii,elements as periodic
    n=len(x)
    z=[periodic.charge(a) for a in elements]
    cov=radii.COVALENT[z]*BOHR
    if edges is None:
        edges=[[i+1,j+1] for i in range(n) for j in range(i) if
               np.linalg.norm(x[i]-x[j])<1.23*(cov[i]+cov[j])]
    require(isinstance(edges,list) and all(isinstance(e,list) and len(e)==2 and
            e[0]!=e[1] and all(type(i)==int and 1<=i<=n for i in e) for e in edges),
            'Use one-based atom pairs in bonds')
    adj=[set() for i in range(n)]
    for a,b in edges:
        adj[a-1].add(b-1)
        adj[b-1].add(a-1)
    def component(i,skip=None):
        front=[i]
        seen={i}
        while front:
            j=front.pop()
            for k in adj[j]-seen:
                if {j,k}!=skip:
                    front.append(k)
                    seen.add(k)
        return sorted(seen)
    require(len(component(0))==n,'Use one connected molecule or specify bonds')
    rotors=[]
    for i,ns in enumerate(adj):
        for j in sorted(ns):
            if i<j and min(len(ns),len(adj[j]))>1:
                side=component(j,{i,j})
                if i not in side:
                    rotors.append((i,j,side))
    # Nuclear labels are graph colours. Never use a reflection as a rotation.
    colors=[(a,i+1 in sites,len(adj[i])) for i,a in enumerate(elements)]
    for _ in range(n):
        signatures=[(colors[i],tuple(sorted(colors[j] for j in adj[i]))) for i in range(n)]
        ids={v:k for k,v in enumerate(dict.fromkeys(signatures))}
        cols=[ids[s] for s in signatures]
        if cols==colors:
            break
        colors=cols
    order=sorted(range(n),key=lambda i:(colors.count(colors[i]),-len(adj[i]),i))
    def permutations(p,taken):
        if len(p)==n:
            yield np.array([p[i] for i in range(n)])
            return
        check()
        i=order[len(p)]
        for j in range(n):
            if j not in taken and colors[i]==colors[j] and all(
                    (k in adj[i])==(l in adj[j]) for k,l in p.items()):
                yield from permutations({**p,i:j},taken|{j})
    return adj,rotors,permutations({},set()),cov


def align(x,y):
    a=x-x.mean(axis=0)
    b=y-y.mean(axis=0)
    u,_,v=np.linalg.svd(b.T@a)
    u[:,-1]*=np.linalg.det(u@v)
    return b@u@v+x.mean(axis=0)


def _alignment(x,y,symmetries,threshold=None):
    """Exact nearest rotation, or the first match for a duplicate query.

    For aligned coordinate residuals e_i the reverse triangle inequality gives
    sum_{i<j} (d_ij - d'_ij)^2 <= sum_{i<j} |e_i - e_j|^2
        <= n * sum_i |e_i|^2 = n^2 * RMSD^2.
    This only prunes candidates. Actual decisions always use the original
    labelled Kabsch calculation, never an alignment allowing reflection.
    """
    n=len(x)
    best,point=math.inf,None
    def visit(perm):
        nonlocal best,point
        aligned=align(x,y[perm])
        rms=float(np.linalg.norm(aligned-x)/math.sqrt(n))
        if rms<best:
            best,point=rms,aligned
        return threshold is not None and rms<=threshold

    if (not isinstance(symmetries,(list,tuple,np.ndarray)) or len(symmetries)<6
            or n>64 or x.dtype!=np.float64 or y.dtype!=np.float64):
        for perm in symmetries:
            if visit(perm):
                break
        return best,point

    if visit(symmetries[0]):
        return best,point
    from scipy.spatial.distance import cdist,pdist
    left=pdist(x)
    right=cdist(y,y)
    i,k=np.triu_indices(n,1)
    # Include ties and near ties even for translated geometries. Preserve
    # permutation order, since it determines the path in an exact tie.
    guard=256*n*np.finfo(float).eps*max(1.,np.max(np.abs(x)),np.max(np.abs(y)))
    block=max(1,32768//max(1,len(i)))
    for start in range(1,len(symmetries),block):
        perms=np.asarray(symmetries[start:start+block])
        delta=right[perms[:,i],perms[:,k]]
        delta-=left
        bound=np.sqrt(np.einsum('ij,ij->i',delta,delta))/n
        limit=best if threshold is None else threshold
        for index in np.flatnonzero(~(bound>limit+guard)):
            if threshold is None and bound[index]>best+guard:
                continue
            if visit(perms[index]):
                return best,point
    return best,point


def closest(x,y,symmetries):
    return _alignment(x,y,symmetries)


def _duplicate(x,y,symmetries,threshold):
    return _alignment(x,y,symmetries,threshold)[0]<=threshold


def proposals(elements,x,adj,rotors,cov,symmetries,j,check):
    i,k=np.triu_indices(len(x),1)
    d0=np.linalg.norm(x[i]-x[k],axis=1)
    degree=np.array([1 if b in adj[a] else 2 if adj[a]&adj[b] else 3 for a,b in zip(i,k)])
    force=np.select([degree==1,degree==2],[36.,5.],default=0.)
    # A soft-core dispersion/repulsion proxy with restrained 1-2 and 1-3
    # distances. Perturb its scale to measure disagreement in relative scores.
    size=1.85*(cov[i]+cov[k])+.6
    outer=degree==3
    restrained=bool(outer.any())
    def mm(coords,scale=1.,anchor=None):
        dx=coords.reshape(-1,3)[i]-coords.reshape(-1,3)[k]
        r=np.sqrt((dx*dx).sum(axis=1)+1e-12)
        dr=r-d0
        score=.5*np.dot(force,dr*dr)
        if restrained:
            softened=r*r+.20
            t=np.where(outer,(size*scale/np.sqrt(softened))**6,0)
            score+=(.004*(t*t-2*t)).sum()
        if anchor is None:
            return float(score)
        radial=force*dr/r
        if restrained:
            radial-=.048*t*(t-1)/softened
        g=np.zeros_like(x)
        pair=dx*radial[:,None]
        np.add.at(g,i,pair)
        np.add.at(g,k,-pair)
        if not restrained:
            return float(score),g.ravel()
        # Reuse distances, but keep the two gradient accumulation passes
        # separate so L-BFGS-B sees the same rounding and line search.
        displacement=np.where(outer,r-anchor,0.)
        restraint=.06*displacement[:,None]*dx/r[:,None]
        np.add.at(g,i,restraint)
        np.add.at(g,k,-restraint)
        return float(score)+.03*float(displacement@displacement),g.ravel()
    mlp=None
    if 'mlp' in j:
        cls=runpy.run_path(str(Path(__file__).with_name('mlp_search.py')))['PairModel']
        mlp=cls({**j['mlp'],'memoryMB':j.get('memoryMB',1024),'maxSeconds':j.get('maxSeconds',300)})
    # Keep successive torsional seeds in separate basins during the cheap
    # relaxation. Remove this restraint completely for scoring and DFT.
    def proposal(q):
        check()
        if mlp is None:
            return mm(q,anchor=anchor)
        value=mlp.evaluate(elements,q.reshape(-1,3),None)
        if value is None:
            raise ValueError('MLP distance outside the training domain')
        return value[0],-value[1].ravel()
    pool=[]
    rng=np.random.default_rng(j.get('seed',104))
    skipped=merged=0
    for step in range(j.get('samples',48)):
        check()
        q=x.copy() if step==0 or not pool else pool[int(rng.integers(min(6,len(pool))))]['x'].copy()
        if step:
            if rotors:
                for ri in rng.choice(len(rotors),size=int(rng.integers(1,len(rotors)+1)),replace=False):
                    a,b,side=rotors[ri]
                    axis=q[b]-q[a]
                    angle=rng.uniform(-np.pi,np.pi)
                    q[side]=q[a]+Rotation.from_rotvec(angle*axis/np.linalg.norm(axis)).apply(q[side]-q[a])
            else:
                q+=rng.normal(0,.17,q.shape)
        anchor=np.linalg.norm(q[i]-q[k],axis=1)
        try:
            res=minimize(proposal,q.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':100,'gtol':2e-5})
        except ValueError as exc:
            if mlp is None or 'MLP distance' not in str(exc):
                raise
            skipped+=1
            continue
        q=res.x.reshape(-1,3)
        if not res.success or not np.isfinite(q).all() or np.min(np.linalg.norm(q[i]-q[k],axis=1))<.40:
            skipped+=1
            continue
        if mlp is None:
            res.fun=mm(q)
        other=next((p for p in pool if _duplicate(p['x'],q,symmetries,j.get('rmsdA',.10))),None)
        if other is not None:
            merged+=1
            if other['score']<=res.fun:
                continue
            pool=[p for p in pool if p is not other]
        central=res.fun if mlp is None else mm(q)
        scores=np.array([mm(q,.94),central,mm(q,1.06)]) if restrained else np.full(3,central)
        pool.append(dict(x=q,score=float(res.fun),scores=scores))
        pool.sort(key=lambda p:p['score'])
    require(pool,'No admissible candidates in the proposal model')
    baseline=pool[0]['scores']
    for p in pool:
        p['spread']=float(np.std(p['scores']-baseline))
    selected=[pool[0]]
    remaining=pool[1:]
    distances={}
    while remaining and len(selected)<j.get('refine',4):
        check()
        def acquisition(p):
            # Only the newly selected structure can lower this minimum.
            rms=closest(p['x'],selected[-1]['x'],symmetries)[0]
            mind=min(distances.get(id(p),math.inf),rms)
            distances[id(p)]=mind
            return p['score']-j.get('uncertaintyWeight',1.)*p['spread']-.025*min(2,mind)
        best=min(remaining,key=acquisition)
        selected.append(best)
        remaining=[p for p in remaining if p is not best]
    return selected,dict(samples=j.get('samples',48),merged=merged,excluded=skipped,
            unique=len(pool),selected=len(selected),rotatableBridges=len(rotors),symmetries=len(symmetries),
            model='pair MLP' if mlp else 'restrained distances and soft dispersion',
            validation=mlp.validation if mlp else None)


def wkb(images,energies,masses,attempt=None):
    # Piecewise linear quadrature of sqrt(max(V-E,0)), with endpoint
    # electronic energy as the incident level. No inferred prefactor.
    dx=np.diff(images,axis=0)*1e-10
    ds=np.sqrt(np.einsum('nij,i,nij->n',dx,np.asarray(masses)*AMU,dx))
    excess=(np.array(energies)-energies[0])*HA
    p=np.sqrt(2*np.maximum(excess,0.))
    integral=float(ds@((p[1:]+p[:-1])*.5)/hbar)
    valid=bool(max(excess)>0 and excess[-1]<=1e-8*HA)
    prob=math.exp(-2*integral) if valid else None
    return dict(actionOverHbar=integral,transmission=prob,
                ratePerSecond=attempt*prob if valid and attempt else None,
                status='screening' if valid else 'no resolved barrier or exit above incident energy')


def calculate(j):
    from pyscf import lib,gto,dft,scf
    from pyscf.data import elements as periodic
    start=time.perf_counter()
    def integer(key,default):
        value=j.get(key,default)
        require(type(value)==int and value>=1,'Invalid '+key)
        return value
    memory=integer('memoryMB',1024)
    deadline=start+integer('maxSeconds',300)
    lib.num_threads(integer('cores',1))
    def check(*args):
        if time.perf_counter()>deadline:
            raise TimeoutError('Conformer study time budget exceeded')
    samples=integer('samples',48)
    refine=integer('refine',4)
    cycles=integer('maxCycle',100)
    steps=integer('maxSteps',60)
    images=integer('images',11)
    level=j.get('gridLevel',1)
    require(type(level)==int and 0<=level<=6 and images>=3,'Check gridLevel or images')
    tol=j.get('gradientTolerance',3e-5)
    noise=j.get('tieHa',1e-6)
    require(1e-8<=tol<=1e-3 and 0<noise<1 and 0<j.get('rmsdA',.10)<2 and
            0<=j.get('uncertaintyWeight',1.)<=100,'Check numerical thresholds')
    attempt=j.get('attemptFrequencyHz')
    require(attempt is None or (type(attempt) in (int,float) and math.isfinite(attempt) and attempt>0),'Invalid attemptFrequencyHz')
    basis=j.get('basis','sto-3g').lower()
    xc=j.get('xc','lda,vwn').lower()
    local=j.get('localBatches',False)
    require(type(local)==bool and (not local or xc=='lda,vwn'),'Local integration is available for lda,vwn')
    require(re.fullmatch('[a-z0-9][a-z0-9+*,()_-]*',basis) and
            basis.replace('-','').replace('_','') in gto.basis.ALIAS and
            xc in ('lda,vwn','pbe','pbe0','b3lyp'),'Choose a supported molecular functional and installed basis')
    atoms=j['atoms']
    elements=[a['el'] for a in atoms]
    x=np.array([[a[k] for k in 'xyz'] for a in atoms],float)
    n=len(atoms)
    require(n>1 and np.isfinite(x).all() and all(re.fullmatch('[A-Z][a-z]?',el) and
        0<periodic.charge(el)<=18 for el in elements) and type(j.get('charge',0))==int and
        j.get('multiplicity',1)==1,'Use a closed-shell H-Ar molecule with finite coordinates')
    sites=j['sites']
    require(isinstance(sites,list) and 1<=len(sites)<n and all(type(i)==int and
            1<=i<=n and elements[i-1]=='H' for i in sites) and len(set(sites))==len(sites),
            'Select distinct H sites (1-based). Leave a clamped anchor.')
    require(memory>=256 and n*(n*192+32*samples+images*32)<memory*1024**2*.25,'Increase memoryMB or reduce sample count')
    base=gto.M(atom=list(zip(elements,x)),charge=j.get('charge',0),unit='Angstrom',
               basis=basis,spin=0,verbose=0,max_memory=memory)
    require(0<base.nelectron<2*base.nao,'Virtual orbitals are required')
    q=len(sites)
    require(8*(2*base.nao**4+2*q*base.nao**2*23**2+q*(q-1)//2*23**4)<.6*memory*1024**2,'Increase memoryMB for NEO integrals')
    adj,rotors,perms,cov=graph(elements,x,j.get('bonds'),sites,check)
    symmetries=[]
    for perm in perms:
        require((len(symmetries)+1)*(256+8*n)<memory*1024**2*.05,'Symmetry enumeration exceeds memoryMB')
        symmetries.append(perm)
    selected,sampling=proposals(elements,x,adj,rotors,cov,symmetries,j,check)
    screening=runpy.run_path(str(Path(__file__).with_name('local_batches.py')))['molecular_lda']
    neo=runpy.run_path(str(Path(__file__).with_name('isotope_pcet.py')))['_neo']
    warnings=['Exploratory rankings within the retained structures at DFT stationary geometries. No Hessian, free energy or global-minimum proof.',
              'Proposal score spread is sensitivity to repulsion distances, not a calibrated uncertainty.',
              'Compare RHF and paired NEO-HF separately. NEO values include the kinetic energy of the selected nuclei.']
    counts={'DFT':0,'analyticGradients':0,'NEO':0}
    screens=[]
    def electronic(coords,dm=None,opt=False,full=False):
        check()
        mol=base.set_geom_(coords,unit='Angstrom',inplace=False)
        mf=dft.RKS(mol)
        mf.xc=xc
        mf.chkfile=None
        mf.grids.level=level
        mf.small_rho_cutoff=0
        mf.conv_tol=1.e-11
        mf.max_cycle=cycles
        mf.callback=check
        tile=screening(mf,1e-14,memory*1024**2//16,check) if local and not full else None
        counts['DFT']+=1
        mf.kernel(dm0=dm)
        require(mf.converged,'DFT did not converge')
        if tile is not None:
            screens.append(tile.stats())
        if opt:
            counts['analyticGradients']+=1
            grad=mf.nuc_grad_method()
            grad.grid_response=True
            return mf,grad.kernel()
        return mf
    def atoms_at(y):
        return [dict(el=a,x=float(b),y=float(c),z=float(d)) for a,(b,c,d) in zip(elements,y)]
    rows=[]
    history=[]
    idx,kdx=np.triu_indices(n,1)
    def optimize(y):
        dm=None
        def value(u):
            nonlocal dm
            mf,g=electronic(u.reshape(-1,3)*BOHR,dm,True)
            dm=mf.make_rdm1()
            return float(mf.e_tot),g.ravel()
        res=minimize(value,y.ravel()/BOHR,jac=True,method='BFGS',options={'gtol':tol,'maxiter':steps})
        final=res.x.reshape(-1,3)*BOHR
        ref,grad=electronic(final,opt=True,full=True)
        require(float(np.max(np.abs(grad)))<=tol,f'Final gradient {abs(grad).max():.6g} exceeds gradientTolerance after {res.nit} steps')
        require(abs(ref.e_tot-res.fun)<1e-8,'Full quadrature or fresh electronic guess disagrees')
        d=np.linalg.norm(final[idx]-final[kdx],axis=1)
        r=cov[idx]+cov[kdx]
        bonded=np.array([b in adj[a] for a,b in zip(idx,kdx)])
        require(not np.any((bonded&(d>1.5*r))|(~bonded&(d<1.04*r))),'Connectivity changed')
        return final,ref,float(np.max(np.abs(grad))),int(res.nit),float(ref.e_tot-res.fun)
    for number,p in enumerate(selected,1):
        item=dict(id=number,scoreEV=p['score'],spreadEV=p['spread'],initial=atoms_at(p['x']))
        history.append(item)
        try:
            final,ref,grad,it,change=optimize(p['x'])
            item.update(dftHa=float(ref.e_tot),maxGradientHaBohr=grad,steps=it,
                        recheckDeltaHa=change,atoms=atoms_at(final))
            other=next((row for row in rows if _duplicate(row['x'],final,symmetries,j.get('rmsdA',.10))),None)
            if other is not None:
                item.update(status='merged',equivalentTo=other['id'])
                continue
            hf=scf.RHF(ref.mol)
            hf.chkfile=None
            hf.conv_tol=1.e-11
            hf.max_cycle=cycles
            hf.callback=check
            hf.kernel()
            require(hf.converged,'RHF anchor failed')
            result=neo(ref.mol,hf,sites,cycles,[],deadline)
            counts['NEO']+=2
            check()
            item.update(status='retained',rhfHa=float(hf.e_tot),
                        H=result['H']['energyHa'],D=result['D']['energyHa'],
                        deltaHDHa=result['deltaEnergyHa'])
            rows.append({**item,'x':final})
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as err:
            item.update(status='excluded',reason=str(err))
    def rank(method):
        order=sorted(rows,key=lambda row:row[method])
        return [dict(id=r['id'],energyHa=r[method],relativeHa=r[method]-order[0][method]) for r in order]
    ranks={k:rank(k) for k in ('dftHa','rhfHa','H','D')}
    status='insufficient'
    complete=not any(r['status']=='excluded' for r in history)
    if len(rows)>1 and complete:
        status='unresolved' if min(ranks[k][1]['relativeHa'] for k in ('H','D'))<=noise else (
            'candidate inversion' if ranks['H'][0]['id']!=ranks['D'][0]['id'] else 'same leader')
    path=None
    if len(rows)>1 and j.get('path',True):
        a,b=sorted(rows,key=lambda r:r['dftHa'])[:2]
        _,target=closest(a['x'],b['x'],symmetries)
        frames=np.linspace(target,a['x'],images)
        # Same labelled mapping at all intermediate points. No duplicate SCFs at endpoints.
        energies=[b['dftHa']]
        try:
            for frame in frames[1:-1]:
                require(np.min(np.linalg.norm(frame[idx]-frame[kdx],axis=1))>.35,
                        'Linear trial path has colliding atoms')
                energies.append(float(electronic(frame,full=True).e_tot))
            energies.append(a['dftHa'])
            masses=base.atom_mass_list(isotope_avg=True).astype(float)
            path=dict(fromId=b['id'],toId=a['id'],method='aligned Cartesian interpolation / WKB',
                      positionsA=frames.tolist(),energiesHa=energies,barrierHa=max(energies)-energies[0],
                      attemptFrequencyHz=attempt)
            for isotope,weight in [('H',1.00782503223),('D',2.01410177812)]:
                masses[np.array(sites)-1]=weight
                path[isotope]=wkb(frames,energies,masses,attempt)
            warnings.append('Trial path on the BO-DFT surface only. Rates require a supplied attempt frequency. No saddle, minimum action or instanton prefactor is inferred.')
        except (ValueError,RuntimeError) as exc:
            path=dict(status='unresolved',reason=str(exc))
    check()
    return dict(format='aether.quantum-conformers.v1',kind='quantumConformers',sampling=sampling,
                seed=j.get('seed',104),sites=sites,basis=basis,xc=xc,gridLevel=level,counts=counts,
                screening=screens[-1] if screens else None,rankings=ranks,rankingStatus=status,
                converged=bool(rows) and complete,candidates=history,trialPath=path,
                tieHa=noise,seconds=time.perf_counter()-start,warnings=warnings)
