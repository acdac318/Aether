"""Resource-checked periodic Kohn–Sham studies. UTF-8 JSON on stdin and stdout."""
import contextlib
import json
import math
import os
import re
import sys
import time

HA_EV = 27.211386245981
BOHR_A = 0.529177210903
DEFAULTS = dict(kind="bands", mesh=[2,2,2], path=[], pathSteps=4, basis="gth-szv",
                pseudo="gth-pade", xc="lda,vwn", precision=1e-5, cores=2, pdos=True, integration="fft",
                memoryMB=1024, maxCycles=40, maxSeconds=600)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _distance_cutoff(radius):
    # Preserve the reference test sqrt(min r^2) < radius at the last bit.
    boundary=radius*radius
    while math.sqrt(boundary)<radius:
        boundary=math.nextafter(boundary,math.inf)
    while math.sqrt(math.nextafter(boundary,0.))>=radius:
        boundary=math.nextafter(boundary,0.)
    return boundary

def _sp_shells(cell):
    import numpy as np
    if cell.cart or cell.dimension!=3:return None
    result=[]
    for first,last,lo,hi in cell.aoslice_by_atom():
        first,last,lo,hi=map(int,(first,last,lo,hi))
        if lo<0 or hi>cell.nao or last-first not in (1,2) or hi-lo!=(1 if last-first==1 else 4):return None
        ex=cell.bas_exp(first)
        if np.shape(ex)!=(4,):return None
        par=np.zeros(12)
        par[:4]=ex
        for i in range(first,last):
            l=i-first
            if (cell.bas_angular(i)!=l or cell.bas_nctr(i)!=1 or
                    not np.array_equal(cell.bas_exp(i),ex)):return None
            par[4+4*l:8+4*l]=cell._libcint_ctr_coeff(i).ravel()*math.sqrt((2*l+1)/(4*math.pi))
        if not np.isfinite(par).all() or np.min(ex)<=0:return None
        result.append((first,last,lo,hi,par))
    return result

def _gamma_sp_callback(cell,original,kernel):
    """Specialize the real Gamma grid for four-primitive s or s+p shells."""
    import ctypes
    import numpy as np
    from pyscf.pbc.gto.eval_gto import BLKSIZE,_estimate_rcut,get_lattice_Ls
    from pyscf import lib
    shells=_sp_shells(cell)
    if BLKSIZE!=56 or not shells:return None
    p,n,r=ctypes.c_void_p,ctypes.c_size_t,ctypes.c_double
    kernel.argtypes=[p,n,p,n,p,r,r,p,p,p]
    kernel.restype=ctypes.c_int
    rc=_estimate_rcut(cell,0)
    if rc.shape!=(cell.nbas,) or not np.isfinite(rc).all() or min(rc)<1.e-6 or max(rc)>1000:return None
    ls=get_lattice_Ls(cell,rcut=rc.max())
    if ls.ndim!=2 or ls.shape[1]!=3 or not len(ls):return None
    ls=ls[np.argsort(lib.norm(ls,axis=1),kind='stable')]
    cut=[_distance_cutoff(float(x)) for x in rc]
    with np.errstate(under="ignore"):
        table=np.exp(np.arange(746*32+1,dtype=np.float64)*(-1./32.))
    def call(name,coords,*args,**kw):
        if len(args)!=2 or not isinstance(coords,np.ndarray):return original(name,coords,*args,**kw)
        comp,kpts=args
        size=len(coords)
        mask=kw.get('non0tab')
        blocks=(size+55)//56
        if (size==0 or name!='GTOval_sph_deriv0' or comp!=1 or np.shape(kpts)!=(1,3) or np.any(kpts)
                or np.shape(coords)!=(size,3) or any(k!='non0tab' and v is not None for k,v in kw.items())
                or mask is not None and (not isinstance(mask,np.ndarray) or mask.dtype!=np.uint8
                                          or mask.ndim!=2 or mask.shape[0]<blocks or mask.shape[1:]!=(cell.nbas,))):
            return original(name,coords,comp,kpts,**kw)
        xyz=np.require(coords.T,dtype=np.float64,requirements=["C","A"])
        out=np.zeros((cell.nao,size))
        limits=np.full((blocks,2),255,dtype=np.uint8)
        for first,last,lo,hi,par in shells:
            centers=np.ascontiguousarray(ls+cell.bas_coord(first),dtype=np.float64)
            if mask is not None:limits[:,:last-first]=mask[:blocks,first:last]
            status=kernel(xyz.ctypes.data,size,centers.ctypes.data,len(ls),par.ctypes.data,
                          cut[first],cut[first+1] if last-first==2 else 0.,limits.ctypes.data,
                          table.ctypes.data,out[lo:hi].ctypes.data)
            if status:return original(name,coords,comp,kpts,**kw)
        # Confirm the installed driver's normalization and shell convention
        # on a complete screening block before accepting any fast samples.
        if not call.points:
            check=dict(kw)
            if mask is not None:check['non0tab']=mask[:1]
            expected=original(name,coords[:56],comp,kpts,**check)[0]
            if not np.allclose(expected,out[:,:56].T,rtol=0.,atol=2.e-14):
                return original(name,coords,comp,kpts,**kw)
        call.points+=size
        return [out.T]
    call.points=0
    return call


def _native_sp(cell,original):
    """Get a cell-local AO evaluator, leaving unsupported installations alone."""
    from pathlib import Path
    import runpy
    backend=Path(__file__).with_name('desktop_native.py')
    if (os.environ.get('AETHER_RUST_GAMMA_SP','auto')=='off' or not backend.is_file()
            or not (os.environ.get('AETHER_RUST_LIBRARY') or (backend.parent.parent/'native').is_dir())
            or any(cell.atom_pure_symbol(i) not in ('H','C','N','O','F') for i in range(cell.natm))):
        return None
    try:
        library=runpy.run_path(str(backend))['kernel_library']()
        kernel=getattr(library,'aether_gamma_sp_v1',None)
        if kernel is not None:return _gamma_sp_callback(cell,original,kernel)
    except (ImportError,AttributeError,KeyError,TypeError,ValueError):
        # Older PySCF or native bindings may not provide these helpers.
        return None


@contextlib.contextmanager
def _fixed_cell_ao(cell, memory_mb, *, enabled=True, spare_mb=None, native_sp=False):
    """Reuse identical AO requests within a single fixed-geometry KRKS.

    Compare the actual coordinates, k points and screening masks. Hand
    mutable arrays back to PySCF without exposing the stored copies.
    """
    import numpy as np
    limit=min(96*2**20,int(memory_mb*2**20)//8)
    if spare_mb is not None:
        limit=min(limit,int(spare_mb*2**20))
    original=getattr(cell,'pbc_eval_gto',None)
    stats=dict(hits=0,entries=0,bytes=0)
    if (not enabled or limit<=0 or not callable(original)
            or 'pbc_eval_gto' in vars(cell)
            or os.environ.get('AETHER_PBC_AO_CACHE','').lower() in ('0','off','false')):
        yield stats
        return
    nao=cell.nao_nr()
    cache={}
    fast=_native_sp(cell,original) if native_sp else None

    def sig(x):
        return None if x is None else (x.shape,x.dtype.str,x.tobytes())

    def block(eval_name,coords,*args,**kw):
        if (len(args)!=2 or eval_name not in ('GTOval_sph_deriv0','GTOval_sph_deriv1')
                or any(k!='non0tab' and v is not None for k,v in kw.items())):
            return original(eval_name,coords,*args,**kw)
        comp,kpts=args
        mask=kw.get('non0tab')
        if (not isinstance(coords,np.ndarray) or not isinstance(kpts,np.ndarray)
                or kpts.ndim!=2 or comp not in (1,4)
                or (mask is not None and not isinstance(mask,np.ndarray))):
            return original(eval_name,coords,*args,**kw)
        # PySCF PBC initializes an omitted image-count table with 0xff.
        # Partially screened tables must still match byte for byte.
        if mask is not None and mask.dtype==np.uint8 and np.all(mask==255):
            mask=None
        key_size=coords.nbytes+kpts.nbytes+(0 if mask is None else mask.nbytes)
        if key_size+16*len(coords)*len(kpts)*comp*nao>limit:
            return original(eval_name,coords,*args,**kw)
        key=(eval_name,comp,sig(kpts),sig(mask),sig(coords))
        if key in cache:
            stats['hits']+=1
            return [a.copy(order='K') for a in cache[key]]
        result=(fast or original)(eval_name,coords,*args,**kw)
        if type(result) is list and all(type(a) is np.ndarray for a in result):
            size=key_size+sum(a.nbytes for a in result)
            if stats['bytes']+size<=limit and len(cache)<128:
                cache[key]=[a.copy(order='K') for a in result]
                stats['entries']+=1
                stats['bytes']+=size
        return result

    cell.pbc_eval_gto=block
    try:
        yield stats
    finally:
        del cell.pbc_eval_gto
        if fast is not None and fast.points:stats['nativeGammaSPPoints']=fast.points
        cache.clear()


def compute_threads(cores):
    """Never request more OMP workers than this process can actually schedule."""
    available=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)
    require(type(cores) is int and 1<=cores<=available,
            f"Requested cores must be in the current CPU allocation (1–{available})")


def validate(job):
    require(isinstance(job,dict), "Expected a JSON object")
    unknown = set(job)-set(DEFAULTS)-{"atoms","cell","crystalName"}
    require(not unknown, "Unknown bands option: "+", ".join(sorted(unknown)))
    p = {**DEFAULTS,**job}
    require(p["kind"]=="bands", "Expected kind=bands")
    if "crystalName" in p:
        require(isinstance(p["crystalName"],str) and len(p["crystalName"])<=80 and p["crystalName"].isprintable(), "Use a short crystal name")
    def triple(v, limit):
        return isinstance(v,list) and len(v)==3 and all(
            type(x) in (float,int) and -limit<=x<=limit for x in v)
    cell=p.get("cell")
    require(isinstance(cell,list) and len(cell)==3 and all(triple(r,1e6) for r in cell),
            "Use three Cartesian lattice rows in Å")
    def cross(a,b):
        return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    cof=[cross(cell[i-2],cell[i-1]) for i in range(3)]
    volume=dot(cell[0],cof[0])
    require(1<=volume and all(volume>=math.sqrt(dot(c,c))*.95 for c in cof),
            "Use a right-handed 3D cell with nonzero volume and reasonable layer spacing")
    atoms=p.get("atoms")
    require(isinstance(atoms,list) and atoms, "Expected atoms per periodic cell")
    positions=[]
    for a in atoms:
        require(isinstance(a,dict) and set(a)=={"el","x","y","z"}
                and isinstance(a["el"],str) and re.fullmatch("[A-Z][a-z]?",a["el"]),
                "Use element symbols and Cartesian x, y, z coordinates")
        r=[a[k] for k in "xyz"]
        require(triple(r,1e6), "Coordinates must be finite Å values")
        frac=[dot(c,r)/volume for c in cof]
        positions.append(frac)
    # A Cartesian displacement <=0.2 Å implies a fractional displacement
    # <=0.2 times the norm of the corresponding reciprocal vector. Bucket
    # candidates on a torus, then retain the original Cartesian test.
    bins=[max(1,int(volume/(.2*math.sqrt(dot(c,c))))) for c in cof]
    buckets={}
    from itertools import product
    shifts=list(product((-1,0,1),repeat=3))
    for frac in positions:
        key=tuple(math.floor(x*n)%n for x,n in zip(frac,bins))
        for shift in shifts:
            neighbor=tuple((x+y)%n for x,y,n in zip(key,shift,bins))
            for old in buckets.get(neighbor,()):
                dr=[x-y-round(x-y) for x,y in zip(frac,old)]
                require(math.sqrt(sum(dot(col,dr)**2 for col in zip(*cell)))>.2,
                        "Duplicate or overlapping sites under periodic boundary conditions")
        buckets.setdefault(key,[]).append(frac)
    for k,lo in (('cores',1),('maxSeconds',1),('memoryMB',256),('maxCycles',1),('pathSteps',1)):
        require(type(p[k]) is int and lo<=p[k]<=sys.maxsize, f"{k} must be a positive machine integer >= {lo}")
    require(type(p["precision"]) in (int,float) and 1e-10<=p["precision"]<=1e-4, "precision outside 1e-10–1e-4")
    require(type(p["pdos"]) is bool, "pdos must be a boolean")
    for k in ('basis','pseudo','xc'):
        require(isinstance(p[k],str) and 1<=len(p[k])<=128,'Specify '+k+' as a short name')
        p[k]=p[k].strip().lower()
    require(re.fullmatch(r'gth-[a-z0-9-]+',p['basis']) and re.fullmatch(r'gth-[a-z0-9-]+',p['pseudo']),
            'Only registered GTH orbital and pseudopotential names are allowed')
    if p['basis'] not in ('gth-szv','gth-dzvp','gth-tzvp','gth-tzv2p') or p['pseudo'] not in ('gth-pade','gth-pbe'):
        from pyscf.gto import basis
        from pyscf.pbc.gto import pseudo
        require(p['basis'].replace('-','') in basis.GTH_ALIAS,'Unknown installed GTH basis')
        require(p['pseudo'].replace('-','') in pseudo.ALIAS,'Unknown installed GTH pseudopotential')
    if p['xc'] not in ('pbe','lda,vwn','hse06'):
        require(p['xc']!='hf' and re.fullmatch(r'[a-z0-9_,. +*()-]+',p['xc']) and '**' not in p['xc'],
                'Expected a density functional name or LibXC mixture')
        from pyscf.dft import libxc
        try:
            hybrid,parts=libxc.parse_xc(p['xc'])
            require(parts and all(math.isfinite(x) and abs(x)<=10 for x in (*hybrid,*(a for _,a in parts))),
                    'Unbounded or empty functional')
            require(libxc.xc_type(p['xc']) in ('LDA','GGA','MGGA') and not libxc.is_nlc(p['xc']),'Unsupported LibXC class')
        except Exception as e:raise ValueError('Check XC name or mixture against the installed LibXC library') from e
    require(p["integration"] in ("fft","multigrid","pair-grid"), "Unknown periodic integration scheme")
    if p["integration"]=="multigrid":
        require(p["xc"]=="lda,vwn" and not p["path"], "Multigrid is available for LDA mesh sampling only")
    if p["integration"]=="pair-grid":
        require(p["mesh"]==[1,1,1] and p["xc"] in ("lda,vwn","pbe") and not p["path"],
                "pair-grid requires Gamma only, LDA/VWN or PBE, and an empty path")
    grid=p["mesh"]
    require(isinstance(grid,list) and len(grid)==3 and all(type(n) is int and n>=1 for n in grid)
            and math.prod(grid)*256<=p['memoryMB']*1024**2, "Use three positive mesh integers within the memory budget")
    path=p["path"]
    require(isinstance(path,list) and (not path or 2<=len(path)) and (len(path)-1)*p["pathSteps"]+1<=p['memoryMB']*1024,
            "Specify zero or at least two vertices within the memory budget")
    for i,vertex in enumerate(path):
        require(isinstance(vertex,dict) and set(vertex)=={"k","label"} and triple(vertex["k"],2)
                and isinstance(vertex["label"],str) and re.fullmatch(r"[\w .()+\-'′ΓΔΣΛ]{0,20}",vertex["label"]),
                "Use fractional reciprocal coordinates k and short labels")
        require(not i or vertex["k"]!=path[i-1]["k"], "Repeated path vertex")
    return p


def interpolate(vertices, steps):
    if not vertices:
        return []
    out=[dict(vertices[0])]
    for a,b in zip(vertices,vertices[1:]):
        for i in range(1,steps):
            out.append(dict(label="", k=[(x*(steps-i)+y*i)/steps for x,y in zip(a["k"],b["k"])]))
        out.append(dict(b))
    return out


def explain(points, edge, tol=1e-4):
    # Compare bands at the insulating filling, including any optional line samples.
    # An indirect gap is established on this sample only if no direct transition ties it.
    v=lambda p:p["energiesEV"][edge-1]
    c=lambda p:p["energiesEV"][edge]
    top=max(points,key=v)
    bottom=min(points,key=c)
    same=min(points,key=lambda x:c(x)-v(x))
    gap=c(bottom)-v(top)
    direct=c(same)-v(same)
    return dict(vbmEV=v(top),cbmEV=c(bottom),vbmK=top["k"],cbmK=bottom["k"],
                signedGapEV=gap,gapEV=max(0.,gap),directGapEV=direct,directK=same["k"],
                metallic=gap<=tol,indirect=gap>tol and direct-gap>tol)


def lowdin(overlap,coeff,slices):
    import numpy as np
    lam,U=np.linalg.eigh(overlap)
    require(min(lam)>1e-9, "Ill-conditioned overlap for Löwdin projections")
    amplitude=(U*np.sqrt(lam))@(U.conj().T@coeff)
    pop=np.abs(amplitude)**2
    require(np.max(np.abs(pop.sum(axis=0)-1))<2e-6, "Projection normalization failed")
    return np.stack([pop[a:b].sum(axis=0) for a,b in slices],axis=1).tolist()

def plan(p,nb,fft_mesh):
    """Estimate working storage before allocating any real-space AO grid."""
    ng=math.prod(int(x) for x in fft_mesh)
    nk=math.prod(p["mesh"])
    line=max(0,(len(p["path"])-1)*p["pathSteps"]+1)
    ns=len(p["atoms"])
    mib=1024**2
    pair=p['integration']=='pair-grid'
    # Account for simultaneous complex DIIS history, coefficients, operators,
    # eigensolver workspace and per-thread buffers. Avoid duplicate path blocks.
    fixed=(128+8*p['cores'])*mib+16*nb**2*(10+25*nk)
    if pair:
        # Pair-integral kernels build the density directly on multigrid levels.
        grid=ng*((256 if p['xc']=='lda,vwn' else 480)+8*p['cores'])
    else:
        grid=16*ng*(2*nb+2*ns+72)
    need=math.ceil((fixed+grid)*1.25/mib)
    spare=max(0,p['memoryMB']-need)*mib
    batch=min(8,line,1+spare//(16*nb*nb*8)) if line else 0
    # Avoid rebuilding the same Kohn-Sham potential for a short tail.
    # Reserve space for complex AO values, GGA derivatives, scratch arrays
    # and the bounded cache before increasing the usual eight-point block.
    if batch==8 and line>8 and p['integration']=='fft' and p['xc'] in ('lda,vwn','pbe'):
        target=min(line,16)
        components=4 if p['xc']=='pbe' else 1
        workspace=16*ng*nb*(nk+target)*(components+3)+128*nb*nb*target
        # A final Gamma-only block uses real arithmetic. Preserve that
        # boundary so degenerate orbitals keep their projection convention.
        gamma_tail=line%16==9 and not any(p['path'][-1]['k'])
        if not gamma_tail and spare>=96*mib+workspace:
            batch=target
    weights=(nk+line)*nb*ns if p['pdos'] else 0
    payload=26*((nk+line)*nb+weights)+nk*nb*5+len(json.dumps(p))+65536
    errors=[]
    if payload*3>p['memoryMB']*mib:
        errors.append("Band output exceeds available working space. Increase memory or turn off PDOS.")
    if need>p['memoryMB']:
        errors.append(f"Estimated {need} MiB exceeds {p['memoryMB']} MiB. Increase memory or review integration, cell and mesh.")
    return dict(aoCount=nb,gridPoints=ng,kPoints=nk,pathPoints=line,pathBatch=int(batch),
                estimatedMiB=need,budgetMiB=p['memoryMB'],estimatedOutputBytes=payload,
                integration=p['integration'],fits=not errors,blockers=errors)


def build_cell(p):
    from pyscf.pbc import gto
    sites=[(a["el"],[a[k] for k in "xyz"]) for a in p["atoms"]]
    cell=gto.Cell(atom=sites,a=p["cell"],unit="Angstrom",precision=p["precision"],
                  basis=p["basis"],pseudo=p["pseudo"],max_memory=p["memoryMB"],verbose=0)
    cell.build()
    return cell


def estimate(job):
    """Resolve the installed basis and FFT dimensions without running SCF."""
    p=validate(job)
    from pyscf import lib
    with lib.with_omp_threads(1):
        cell=build_cell(p)
        return plan(p,cell.nao_nr(),cell.mesh)


def calculate(job):
    started=time.perf_counter()
    p=validate(job)
    compute_threads(p['cores'])
    import numpy as np
    import pyscf
    from pyscf import lib
    from pyscf.pbc import dft
    def deadline(*_):
        if time.perf_counter()-started>p["maxSeconds"]:
            raise TimeoutError("Band calculation exceeded maxSeconds")
    warnings=["Sampled Kohn–Sham eigenvalue differences. Converge cell, mesh, real-space grid and basis before interpreting gaps."]
    if min(p["mesh"])==1:
        warnings.append("At least one mesh axis is sampled only at Γ. Off-grid extrema can be missed.")
    if (p["xc"]=="lda,vwn")!=(p["pseudo"]=="gth-pade"):
        warnings.append("The pseudopotential and functional use different reference approximations.")
    if p['xc'] not in ('lda,vwn','pbe','hse06'):
        warnings.append('User-selected XC and pseudopotential. Confirm transferability and numerical convergence.')
    if p["xc"]=="hse06":
        warnings.append("Screened hybrid HSE06 with FFTDF. Check k-point and exchange convergence separately.")
    with lib.with_omp_threads(p["cores"]):
        cell=build_cell(p)
        deadline()
        nb=cell.nao_nr()
        require(cell.nelectron>0 and cell.nelectron%2==0,"Restricted periodic DFT requires an even valence electron count")
        edge=cell.nelectron//2
        require(edge<nb, "No virtual bands. Expand the electronic basis.")
        resources=plan(p,nb,cell.mesh)
        require(resources['fits']," ".join(resources['blockers']))
        kpts=cell.make_kpts(p["mesh"],wrap_around=True)
        mf=dft.KRKS(cell,kpts=kpts,xc=p["xc"])
        if p["integration"]=="pair-grid":
            from pyscf.pbc.dft import multigrid
            require(hasattr(multigrid,"MultiGridNumInt2"),"Install PySCF with MultiGridNumInt2 support.")
            mf._numint=multigrid.MultiGridNumInt2(cell)
            warnings.append("Pair multigrid at Gamma only. Cross-check against an FFT calculation and a denser k mesh.")
        if p["integration"]=="multigrid":
            from pyscf.pbc.dft import multigrid
            mf._numint=multigrid.MultiGridNumInt(cell)
            warnings.append("Explicit multigrid LDA integration. Compare to finer grids and conventional FFTDF before interpretation.")
        mf.max_cycle=p["maxCycles"]
        mf.conv_tol=min(1e-7,p["precision"]/10)
        mf.callback=deadline
        # Only JSON is returned. No subsequent step reads the scratch HDF5.
        mf.chkfile=None
        with _fixed_cell_ao(cell,p['memoryMB'],spare_mb=p['memoryMB']-resources['estimatedMiB'],
                            native_sp=(p['cores']==1 and p['mesh']==[1,1,1] and nb<=32 and p['xc']=='lda,vwn'),
                            enabled=p['integration']=='fft' and p['xc'] in ('lda,vwn','pbe')) as ao_stats:
            total=float(mf.kernel())
        if 'nativeGammaSPPoints' in ao_stats:
            resources['nativeGammaSPPoints']=ao_stats['nativeGammaSPPoints']
        require(mf.converged and math.isfinite(total),"KRKS did not converge. No gap reported.")
        deadline()
        def rows(coords,k,energies,coefficients):
            e=np.asarray(energies)*HA_EV
            require(e.shape==(len(k),nb) and np.isfinite(e).all(),"Invalid band energies")
            out=[dict(k=q,energiesEV=v) for q,v in zip(coords,e.tolist())]
            if p["pdos"]:
                overlap=mf.get_ovlp(cell,k)
                slices=cell.aoslice_by_atom()[:,2:4]
                for r,s,c in zip(out,overlap,coefficients):
                    r["weights"]=lowdin(s,c,slices)
            return out
        frac=cell.get_scaled_kpts(kpts)
        frac[np.abs(frac)<1e-12]=0
        points=rows(frac.tolist(),kpts,mf.mo_energy,mf.mo_coeff)
        occ=np.asarray(mf.mo_occ)
        for row,occupation in zip(points,occ.tolist()):
            row["occupations"]=occupation
        energies=np.asarray(mf.mo_energy)*HA_EV
        require(abs(occ.sum()-cell.nelectron*len(kpts))<1e-7,"Ambiguous band occupations. Change the k mesh.")
        fermi=float((energies[occ>0].max()+energies[occ==0].min())*.5)
        path=interpolate(p["path"],p["pathSteps"])
        if path:
            k=cell.get_abs_kpts(np.array([v["k"] for v in path]))
            distance=np.r_[0,np.cumsum(np.linalg.norm(np.diff(k,axis=0),axis=1))]/BOHR_A
            batch=resources['pathBatch']
            # The SCF density is fixed for every path block. Start a fresh
            # cache so mesh entries do not crowd out repeated path requests.
            dm=mf.make_rdm1()
            spare=p['memoryMB']-resources['estimatedMiB']-128*nb*nb*(batch-1)/2**20
            with _fixed_cell_ao(cell,p['memoryMB'],spare_mb=spare,
                                enabled=p['integration']=='fft' and p['xc'] in ('lda,vwn','pbe')):
                for i in range(0,len(path),batch):
                    deadline()
                    sample=k[i:i+batch]
                    entries=rows([v["k"] for v in path[i:i+batch]],sample,*mf.get_bands(sample,dm_kpts=dm))
                    for j,entry in enumerate(entries,i):
                        path[j].update(entry,distance=float(distance[j]))
        deadline()
        mesh_summary=explain(points,edge)
        summary=explain(points+path,edge)
        if summary["metallic"]:
            warnings.append("Band overlap or gap below 0.1 meV at the nominal filling. Verify with a dense mesh and a metallic occupation treatment.")
        if path and abs(mesh_summary["gapEV"]-summary["gapEV"])>1e-4:
            warnings.append("Path samples narrow the mesh gap. Repeat SCF with finer sampling.")
        return dict(kind="bands",format="aether.bands.v1",engine="PySCF "+pyscf.__version__,
                    converged=True,cycles=int(mf.cycles),energyHa=total,mesh=p["mesh"],
                    fftMesh=[int(x) for x in cell.mesh],basis=p["basis"],pseudo=p["pseudo"],xc=p["xc"],
                    meshGapEV=mesh_summary["gapEV"],edgeIndex=edge,fermiEV=fermi,
                    projection="symmetric Lowdin" if p["pdos"] else None,
                    points=points,path=path,warnings=warnings,elapsedSeconds=time.perf_counter()-started,
                    settings=p,resources=resources,**summary)


def main():
    try:
        job=json.loads(sys.stdin.buffer.read(131073).decode("utf-8-sig"))
        require(isinstance(job,dict), "Expected a JSON object")
        compute_threads(job.get("cores",2))
        for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
            os.environ[key]=str(job.get("cores",2))
        with contextlib.redirect_stdout(sys.stderr):
            result=calculate(job)
        print(json.dumps(result,allow_nan=False,separators=(",",":")))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        print(json.dumps({"error":str(exc)}))
        return 1
    return 0


if __name__=="__main__":
    sys.exit(main())
