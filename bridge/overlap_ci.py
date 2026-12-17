"""Overlapping correlation increments in atom blocks of a molecular or Gamma cell.
Independent generalization of the dimer-chain idea. All integrals are computed
for the input system. Atomic indices and block-pair indices in JSON start at 1.
"""
import hashlib
import math
import re
import time
import numpy as np


def require(test,message):
    if not test:
        raise ValueError(message)


def blocks(job,system,periodic):
    x=system.atom_coords(unit='Angstrom')
    z=system.atom_charges()
    n=len(z)
    dr=x[:,None,:]-x[None,:,:]
    if periodic:
        lattice=system.lattice_vectors()*.529177210903
        y=dr@np.linalg.inv(lattice)
        y-=np.rint(y)
        # Nearest images for ordinary reduced cells. Supply explicit edges
        # for very skewed cells or a chemically chosen partition.
        dist=np.full((n,n),np.inf)
        for shift in np.ndindex(3,3,3):
            np.minimum(dist,np.linalg.norm((y+np.array(shift)-1)@lattice,axis=2),out=dist)
    else:
        dist=np.linalg.norm(dr,axis=2)
    require(np.min(dist+np.eye(n))>.15,'Check coincident atoms')
    groups=job.get('groups')
    if groups is None:
        require(not system.charge,'Supply groups and blockElectrons for charged molecules')
        groups=[]
        remaining={i for i in range(n) if z[i]%2}
        while remaining:
            i=min(remaining)
            remaining.remove(i)
            j=min(remaining,key=lambda j:(dist[i,j],j))
            remaining.remove(j)
            groups.append([i+1,j+1])
        groups.extend([i+1] for i in range(n) if not z[i]%2)
        groups.sort(key=min)
    require(isinstance(groups,list) and all(isinstance(g,list) and g and
            all(type(i)==int for i in g) for g in groups) and
            sorted(i for g in groups for i in g)==list(range(1,n+1)),
            'groups must partition every atom once using 1-based indices')
    g0=[np.array(g)-1 for g in groups]
    electrons=job.get('blockElectrons',[int(z[g].sum()) for g in g0])
    require(isinstance(electrons,list) and len(electrons)==len(groups) and
            all(type(e)==int and e>0 and e%2==0 for e in electrons)
            and sum(electrons)==system.nelectron,'Specify positive even blockElectrons summing to the total electron count')
    count=len(groups)
    edges=job.get('edges')
    if edges is not None:
        require(isinstance(edges,list) and all(isinstance(a,list) and len(a)==2
            and a[0]!=a[1] and all(type(i)==int and 1<=i<=count for i in a) for a in edges),
            'edges must contain distinct, valid block indices')
        graph=sorted({tuple(sorted([i-1,j-1])) for i,j in edges})
        require(len(graph)==len(edges),'Duplicate block edge')
    else:
        radius=job.get('neighborA')
        require(radius is None or (type(radius) in (int,float) and math.isfinite(radius) and radius>0),'Invalid neighborA')
        links=sorted((dist[np.ix_(g0[i],g0[j])].min(),i,j) for j in range(count) for i in range(j))
        graph=[]
        component=list(range(count))
        for d,i,j in links:
            if radius is not None:
                if d<=radius:
                    graph.append((i,j))
            elif component[i]!=component[j]:
                left,right=component[i],component[j]
                component=[left if v==right else v for v in component]
                graph.append((i,j))
    return groups,electrons,graph


def calculate(job):
    from pyscf import ao2mo,gto,scf,fci,lib
    start=time.perf_counter()
    memory,cores,seconds=(job.get(k,d) for k,d in [('memoryMB',1024),('cores',1),('maxSeconds',300)])
    require(all(type(k)==int and k>0 for k in [memory,cores,seconds]) and memory>=256,'Invalid resource budget')
    lib.num_threads(cores)
    def check(*_):
        if time.perf_counter()-start>seconds:
            raise TimeoutError('Overlap CI time budget exceeded')
    def fit(b):
        require(b<.65*memory*1024**2,'Integral/CI workspace estimate exceeds memoryMB. Reduce the largest block or disable verifyFull.')
    periodic='cell' in job
    basis=job.get('basis','gth-szv' if periodic else 'sto-3g').lower()
    require(re.fullmatch('[a-z0-9][a-z0-9+*,()_-]*',basis) and
            (basis.replace('-','').replace('_','') in gto.basis.ALIAS or (periodic and basis in ('gth-szv','gth-dzvp','gth-tzvp','gth-tzv2p'))),'Select an installed basis name')
    atoms=job.get('atoms')
    require(isinstance(atoms,list) and atoms and all(re.fullmatch('[A-Z][a-z]?',a['el']) and
            all(type(a[k]) in (float,int) and math.isfinite(a[k]) for k in 'xyz') for a in atoms),'Use finite Cartesian atoms in angstrom')
    charge=job.get('charge',0)
    require(type(charge)==int and job.get('multiplicity',1)==1,'Closed-shell systems only')
    opts=dict(atom=[(a['el'],[a[k] for k in 'xyz']) for a in atoms],basis=basis,unit='Angstrom',
              charge=charge,spin=0,verbose=0,max_memory=memory,output=None)
    if periodic:
        from pyscf.pbc import gto as pgto,scf as pscf
        lattice=np.asarray(job['cell'],dtype=float)
        require(not charge and lattice.shape==(3,3) and np.isfinite(lattice).all() and
                np.linalg.det(lattice)>1 and np.linalg.cond(lattice)<100,'Neutral right-handed 3D cells only')
        require(job.get('pseudo','gth-pade')=='gth-pade' and job.get('kmesh',[1,1,1]) in (1,[1,1,1]),'Use Gamma only and GTH-PADE')
        precision=job.get('precision',1e-7)
        require(1e-12<=precision<=1e-5,'Invalid cell precision')
        system=pgto.M(a=lattice,pseudo='gth-pade',precision=precision,**opts)
        fit(math.prod(map(int,system.mesh))*8*(system.nao+16))
        ref=pscf.RHF(system,exxdiv=None)
    else:
        system=gto.M(**opts)
        ref=scf.RHF(system)
    fit(8*(system.natm**2*14+system.nao**2*25))
    groups,pops,edges=blocks(job,system,periodic)
    slices=system.aoslice_by_atom()[:,2:4]
    degree=[0]*len(groups)
    for i,j in edges:
        degree[i]+=1
        degree[j]+=1
    tasks=[(pair,1) for pair in edges]+[((i,),1-d) for i,d in enumerate(degree) if d!=1]
    def space(group_ids):
        atom_ids=sorted(i-1 for b in group_ids for i in groups[b])
        cols=np.concatenate([np.arange(*slices[i]) for i in atom_ids])
        e=sum(pops[i] for i in group_ids)
        n=len(cols)
        require(0<e<=2*n and n<64,'Check electron count or the PySCF determinant representation of this fragment')
        nd=math.comb(n,e//2)**2
        fit(8*(6*n**4+55*nd+2*math.isqrt(nd)*n*n*4))
        return atom_ids,cols,e,nd
    for i in range(len(groups)):
        space([i])
    for ids,_ in tasks:
        space(ids)
    if job.get('verifyFull'):
        space(range(len(groups)))
    ref.conv_tol=1e-11
    ref.callback=check
    ref.kernel()
    require(ref.converged,'Full-system RHF did not converge')
    def real(m):
        require(np.max(abs(m.imag))<1e-10 and np.isfinite(m).all(),'Real finite Gamma integrals required')
        return m.real
    def root(m,exponent):
        w,v=np.linalg.eigh(m)
        require(w[0]>1e-9,'Linear dependence in the AO basis')
        return (v*w**exponent)@v.T
    overlap=real(ref.get_ovlp())
    x=root(overlap,-.5)
    ortho=x@real(ref.get_hcore())@x
    cache={}
    # Use pair indices into the RHF integral cache if present. Avoid repeating
    # the Gamma FFT for every pair of overlapping fragments. Do not allocate a
    # global four-index array merely to serve small fragments.
    pair_cache=getattr(ref,'_eri',None)
    reuse=pair_cache is not None and pair_cache.ndim in (1,2) and not np.iscomplexobj(pair_cache)
    def solve(ids):
        check()
        atom_ids,cols,e,nd=space(ids)
        n=len(cols)
        ix=np.ix_(cols,cols)
        sf=overlap[ix]
        y=root(sf,.5)
        h=y@ortho[ix]@y
        if reuse:
            lo,hi=np.tril_indices(n)
            pairs=cols[lo]*(cols[lo]+1)//2+cols[hi]
            if pair_cache.ndim==2:
                ints=pair_cache[np.ix_(pairs,pairs)]
            else:
                first,second=np.tril_indices(len(pairs))
                ints=pair_cache[pairs[first]*(pairs[first]+1)//2+pairs[second]]
        elif periodic:
            selector=np.eye(system.nao)[:,cols]
            ints=real(ref.with_df.ao2mo(selector,compact=False))
        else:
            sub=system.copy()
            sub._bas=np.ascontiguousarray(system._bas[np.isin(system._bas[:,0],atom_ids)])
            ints=sub.intor('int2e',aosym='s8')
        eri=ao2mo.restore(8,ints,n)
        digest=hashlib.sha256()
        for a in (h,sf,eri):
            digest.update(np.ascontiguousarray(a))
        key=n,e,digest.hexdigest()
        hit=key in cache
        if not hit:
            mol=gto.M(verbose=0,max_memory=memory)
            mol.nelectron=e
            mf=scf.RHF(mol)
            mf.get_hcore=lambda *args:h
            mf.get_ovlp=lambda *args:sf
            mf._eri=eri
            mf.init_guess='1e'
            mf.conv_tol=1e-11
            mf.callback=check
            mf.kernel()
            require(mf.converged,'Block RHF did not converge')
            c=mf.mo_coeff
            solver=fci.direct_spin1.FCI()
            solver.max_memory=memory
            solver.conv_tol=1e-11
            solver.max_cycle=150
            check()
            energy,_=solver.kernel(c.T@h@c,ao2mo.incore.full(eri,c),n,e)
            require(solver.converged,'Block FCI did not converge')
            cache[key]=float(energy-mf.e_tot)
        return dict(blocks=[int(i)+1 for i in ids],electrons=e,orbitals=n,determinants=nd,
                    correlationHa=cache[key],reused=hit,integralSHA256=key[2])
    rows=[dict(solve(ids),coefficient=w) for ids,w in tasks]
    corr=math.fsum(r['coefficient']*r['correlationHa'] for r in rows)
    out=dict(kind='overlapCI',format='aether.overlap-ci.v1',boundary='Gamma' if periodic else 'molecule',
             groups=groups,blockElectrons=pops,edges=[[i+1,j+1] for i,j in edges],terms=rows,
             rhfHa=float(ref.e_tot),correlationHa=corr,energyHa=float(ref.e_tot+corr),basis=basis,
             reusedRHFIntegrals=reuse,
             converged=True,fullSpaceCovered=len(tasks)==1 and len(tasks[0][0])==len(groups),
             warnings=['Projected pair increments omit higher-body and unselected correlations. The sum is not variational. Solver convergence alone does not establish accuracy.'])
    if periodic:
        out.update(mesh=system.mesh.tolist(),precision=precision,pseudo='gth-pade',exxdiv=None)
        out['warnings'].append('Finite Gamma cell with FFT density fitting. No k-mesh, finite-size or basis limit implied.')
    if job.get('verifyFull'):
        # Independent full solver uses the original reference MOs and unprojected h.
        c=ref.mo_coeff
        g=ref.with_df.ao2mo(c) if periodic else ao2mo.kernel(system,c)
        ci=fci.direct_spin1.FCI()
        ci.max_memory=memory
        ci.conv_tol=1e-11
        ci.max_cycle=150
        check()
        full,_=ci.kernel(c.T@ref.get_hcore()@c,g,system.nao,system.nelectron,ecore=system.energy_nuc())
        require(ci.converged,'Reference FCI did not converge')
        out.update(fullFCIHa=float(full),errorHa=float(out['energyHa']-full))
    check()
    out['seconds']=time.perf_counter()-start
    return out
