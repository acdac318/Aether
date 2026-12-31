"""Atomic space-group operations and exact integer reciprocal-mesh orbits."""
import json
import math
import re
import sys
import time
from types import SimpleNamespace
import numpy as np
from scipy.spatial import cKDTree


def check(ok,msg):
    if not ok: raise ValueError(msg)


def lattice_group(a,tol):
    # With row lattice vectors, each row of R is the expansion of a
    # transformed lattice vector. Dual lengths bound all integer coefficients.
    inv=np.linalg.inv(a)
    lengths=np.linalg.norm(a,axis=1)
    bounds=np.floor((max(lengths)+tol)*np.linalg.norm(inv,axis=0)).astype(int)
    check(math.prod(2*int(n)+1 for n in bounds)<=250000,'Use a reduced lattice basis for this skew cell')
    vec=np.indices(2*bounds+1).reshape(3,-1).T-bounds
    norms=np.linalg.norm(vec@a,axis=1)
    sets=[vec[abs(norms-r)<=tol] for r in lengths]
    shape=tuple(map(len,sets))
    count=math.prod(shape)
    check(count<=300000,'Too many lattice candidates. Reduce the tolerance.')
    # Preserve the Cartesian-product order. Integer volume is an exact
    # first filter, then check the same polar residual in bounded batches.
    for start in range(0,count,4096):
        idx=np.unravel_index(np.arange(start,min(start+4096,count)),shape)
        x,y,z=(s[i].astype(np.int64,copy=False) for s,i in zip(sets,idx))
        det=np.einsum('ij,ij->i',x,np.cross(y,z))
        keep=np.abs(det)==1
        if not np.any(keep):continue
        r=np.stack((x[keep],y[keep],z[keep]),axis=1)
        u,_,v=np.linalg.svd(inv@r@a)
        errors=np.linalg.norm(r@a-a@(u@v),axis=2).max(axis=1)
        for j in np.flatnonzero(errors<=tol):
            yield r[j].copy(),float(errors[j])


def _verify_closure(found):
    """Check every right product by a generating set, including translations."""
    rotations=np.asarray([op[0] for op in found],dtype=np.int64)
    perms=np.asarray([op[2] for op in found])
    catalog={(r.tobytes(),int(p[0])):i for i,(r,p) in enumerate(zip(rotations,perms))}
    check(len(catalog)==len(found),'Ambiguous symmetry operations')
    error='Inconsistent group at this tolerance. Tighten toleranceA.'
    identity=catalog.get((np.eye(3,dtype=np.int64).tobytes(),0))
    check(identity is not None and np.array_equal(perms[identity],np.arange(perms.shape[1])),error)
    reached={identity}
    tables=[]
    for i in range(len(found)):
        if i in reached:continue
        # A rotation and the image of site zero uniquely address a product.
        # Verify the *whole* permutation before accepting the new generator.
        products=rotations@rotations[i]
        mapped=perms[i,perms[:,0]]
        table=[catalog.get((r.tobytes(),int(j))) for r,j in zip(products,mapped)]
        check(None not in table and np.array_equal(perms[i,perms],perms[table]),error)
        tables.append(table)
        # By associativity every word in these generators is now certified.
        pending=list(reached)
        while pending:
            j=pending.pop()
            for transition in tables:
                k=transition[j]
                if k not in reached:
                    reached.add(k)
                    pending.append(k)
        if len(reached)==len(found):break


def operations(a,f,types,tol):
    radius=tol/np.linalg.svd(a,compute_uv=False)[-1]
    check(radius<.1,'Use a tighter tolerance or reduced basis')
    tree=cKDTree(f,boxsize=1.)
    ambiguous='Overlapping or ambiguous sites. Check coordinates and tolerance.'
    nearest_pair=tree.query(f,k=[2])[0].min()
    check(nearest_pair>3*radius,ambiguous)
    anchor=np.flatnonzero(types==np.argmin(np.bincount(types)))
    found=[]
    candidates=list(lattice_group(a,tol))
    check(candidates,'No valid operations')
    check(len(anchor)*len(f)*len(candidates)<=100_000_000,'Reduce the repeated motif to a smaller cell')
    rotations=np.asarray([r for r,_ in candidates])
    # With one anchor fixed, two opposite site errors can add. Only the
    # candidate search needs 2R. Final Cartesian residuals still use tol.
    search=2*radius*(1+1e-10)
    close=nearest_pair<=2*search
    site_ids=np.arange(len(f))
    probe=np.linspace(0,len(f)-1,12,dtype=int) if len(f)>32 else None
    typed=np.append(types,-1)
    batch=max(1,16384//len(f))
    count=len(anchor)*len(rotations)
    for start in range(0,count,batch):
        ids,which=np.divmod(np.arange(start,min(start+batch,count)),len(anchor))
        r=rotations[ids]
        t=(f[anchor[which]]-f[anchor[0]]@r)%1.
        if probe is not None:
            # A failed necessary test on a few sites rejects a translation.
            # All surviving candidates are checked against every atom.
            _,nearest=tree.query(f[probe]@r+t[:,None,:],distance_upper_bound=search)
            valid=(nearest<len(f)).all(axis=1)
            if not close:valid &= (typed[nearest]==types[probe]).all(axis=1)
            if not valid.any():continue
            r,t,ids=r[valid],t[valid],ids[valid]
        g=f@r
        x=g+t[:,None,:]
        if close:
            # In a crowded motif a site of the wrong species may be closer.
            # Filter by label first and reject ambiguous candidate mappings.
            options=tree.query_ball_point(x,search)
            p=np.full(x.shape[:2],len(f),dtype=np.intp)
            for row,choices in zip(p,options):
                multiple=False
                for j,hits in enumerate(choices):
                    same=[h for h in hits if types[h]==types[j]]
                    if not same:break
                    multiple |= len(same)>1
                    row[j]=same[0]
                else:
                    check(not multiple,ambiguous)
        else:
            _,p=tree.query(x,distance_upper_bound=search)
        valid=(typed[p]==types).all(axis=1)
        if not valid.any():continue
        p,ids,g,t,x=p[valid],ids[valid],g[valid],t[valid],x[valid]
        d=x-f[p]
        t-=np.mean(d-np.rint(d),axis=1)
        t%=1.
        d=g+t[:,None,:]-f[p]
        errors=np.linalg.norm((d-np.rint(d))@a,axis=2).max(axis=1)
        good=(errors<=tol) & (np.sort(p,axis=1)==site_ids).all(axis=1)
        for i in np.flatnonzero(good):
            rot,metric=candidates[ids[i]]
            translation=t[i].copy()
            snap=np.abs(1.-translation)<1e-13
            if snap.any():
                snapped=translation.copy()
                snapped[snap]=0.
                d=g[i]+snapped-f[p[i]]
                snapped_error=np.linalg.norm((d-np.rint(d))@a,axis=1).max()
                if snapped_error<=tol:
                    translation=snapped
                    errors[i]=snapped_error
            found.append((rot,translation,p[i].copy(),float(errors[i]),metric))
        check(len(found)<=512 and len(found)*len(f)<=500000,'Reduce repeated translational copies')
    check(found,'No valid operations')
    _verify_closure(found)
    return found


def orbit_mesh(ops,n,shift,tr):
    matrices=np.unique(np.array([o[0] for o in ops]),axis=0)
    # f' = f R + t, k' = k R^(-T). Replacing all inverses by group
    # elements gives the same orbits, but use the explicit dual transform.
    cof=np.cross(matrices[:,[1,2,0]],matrices[:,[2,0,1]])
    det=np.einsum('ij,ij->i',matrices[:,0],cof[:,0])
    check(np.all(np.abs(det)==1),'Expected unimodular symmetry operations')
    dual=cof*det[:,None,None]
    if tr:dual=np.unique(np.vstack((dual,-dual)),axis=0)
    idx=np.indices(n).reshape(3,-1).T
    best=np.arange(len(idx))
    scaled=dual*n
    valid=~(scaled%n[:,None]).any(axis=(1,2))
    maps=scaled//n[:,None]
    offsets=shift@maps-shift
    valid &= ~(offsets%2).any(axis=1)
    retained=dual[valid]
    # A representative has the smallest linear address in its orbit.
    # Each rejected address points strictly downhill to another member.
    # Only addresses still eligible need to see subsequent operations.
    active=best.copy()
    for m,delta in zip(maps[valid],offsets[valid]):
        j=(idx[active]@m+delta//2)%n
        dest=np.ravel_multi_index(j.T,n)
        lower=dest<active
        best[active[lower]]=dest[lower]
        active=active[~lower]
    for _ in range(len(best).bit_length()):
        parent=best[best]
        if np.array_equal(parent,best):break
        best=parent
    reps=active
    rank=np.full_like(best,-1)
    rank[reps]=np.arange(len(reps))
    links=rank[best]
    check(np.all(links>=0),'Incomplete reciprocal orbits')
    counts=np.bincount(links,minlength=len(reps))
    points=(idx+.5*shift)/n
    k=points[reps]
    k[k>=.5]-=1
    ir=[dict(k=q.tolist(),multiplicity=int(c),weight=float(c/len(idx)),fullIndex=int(i))
        for q,c,i in zip(k,counts,reps)]
    check(sum(v['multiplicity'] for v in ir)==len(idx) and
          abs(math.fsum(v['weight'] for v in ir)-1.)<1e-13,'Missing reciprocal weight')
    return ir,links,points,np.array(retained),len(dual)


def reference(backend,a,f,types,tol,ops,points,links,tr):
    if backend=='none' or backend=='auto' and len(f)>128:
        return dict(status='skipped',backend=None)
    label={}
    if backend in ('auto','spglib'):
        try:import spglib
        except ImportError:
            if backend=='spglib':raise ValueError('spglib is unavailable')
        else:
            ds=spglib.get_symmetry_dataset((a,f,types+1),symprec=tol)
            check(ds is not None,'spglib could not identify symmetry')
            field=lambda k:getattr(ds,k) if hasattr(ds,k) else ds[k]
            label=dict(pointGroup=str(field('pointgroup')),international=str(field('international')),number=int(field('number')))
            mat=np.asarray(field('rotations'))
            vec=np.asarray(field('translations'))
            backend='spglib'
    if backend!='spglib':
        try:
            from pyscf.pbc.symm import geom
            from pyscf.pbc.lib.kpts import map_k_points_fast
        except ImportError:
            if backend=='pyscf':raise ValueError('PySCF is unavailable')
            return dict(status='unavailable',backend=None)
        # Native geometry-only search. Distinct atomic labels encode site
        # classes. No basis, Hamiltonian or electronic calculation is built.
        cell=SimpleNamespace(dimension=3,lattice_vectors=lambda:a,get_scaled_atom_coords=lambda:f,
                             _atom=[('H'+str(k+1),x) for k,x in zip(types,f)],magmom=[0]*len(f))
        raw=geom.search_space_group_ops(cell,tol=tol)
        mat=np.array([v.rot for v in raw])
        vec=np.array([v.trans for v in raw])
        if len(raw):label['pointGroup']=str(geom.get_crystal_class(cell,raw,tol)[0])
        backend='pyscf'
    agree=len(mat)==len(ops)
    if agree:
        for r,t,*_ in ops:
            d=vec[np.all(mat==r.T,axis=(1,2))]-t
            if len(d)==0 or min(np.linalg.norm((d-np.rint(d))@a,axis=1))>tol:
                agree=False
                break
    if len(mat)==0:return dict(status='mismatch',backend=backend,operations=0)
    dual=np.unique(np.rint(np.linalg.inv(mat)).astype(int).transpose(0,2,1),axis=0)
    if tr:dual=np.unique(np.vstack([dual,-dual]),axis=0)
    if backend=='pyscf':
        mapped=map_k_points_fast(points,dual,1e-8)
        mapped=mapped[:,np.all(mapped>=0,axis=0)]
        ids=np.min(mapped,axis=1)
    else:
        # Independent periodic nearest-neighbour mapping also handles shifts
        # and anisotropic meshes that break a subset of space operations.
        tree=cKDTree(points,boxsize=1.)
        ids=np.arange(len(points))
        for w in dual:
            d,m=tree.query(points@w.T)
            if np.max(d)<1e-8:ids=np.minimum(ids,m)
    refs,ind=np.unique(ids,return_inverse=True)
    matches=np.array_equal(ind.ravel(),links)
    return dict(status='matched' if agree and matches else 'mismatch',backend=backend,
                operations=len(mat),spaceOperationsMatch=agree,irreducibleCount=len(refs),
                reciprocalOrbitsMatch=matches,**label)


def calculate(q):
    start=time.perf_counter()
    keys={'kind','cell','atoms','mesh','shift','toleranceA','timeReversal','crossCheck','labels'}
    check(type(q) is dict and not set(q)-keys and q.get('kind')=='crystalSymmetry','Check crystalSymmetry inputs')
    tol=q.get('toleranceA',1e-5)
    check(type(tol) in (float,int) and 1e-9<=tol<=.02,'Use toleranceA between 1e-9 and 0.02 Å')
    tr=q.get('timeReversal',True)
    cross=q.get('crossCheck','auto')
    check(type(tr) is bool and cross in ('auto','pyscf','spglib','none'),'Check timeReversal or crossCheck')
    mesh=q.get('mesh',[8]*3)
    shift=q.get('shift',[0]*3)
    check(isinstance(mesh,list) and len(mesh)==3 and all(type(v) is int and 1<=v<=128 for v in mesh)
          and math.prod(mesh)<=32768,'Use up to 32768 mesh points, 1–128 subdivisions per axis')
    check(isinstance(shift,list) and len(shift)==3 and all(type(v) is int and v in (0,1) for v in shift),
          'Choose 0 or 1 for each half-step shift')
    a=np.asarray(q.get('cell'),float)
    check(a.shape==(3,3) and np.isfinite(a).all() and np.max(abs(a))<=1000 and np.linalg.det(a)>.1,
          'Expected a right-handed 3 × 3 lattice in Å')
    atoms=q.get('atoms')
    check(type(atoms) is list and 1<=len(atoms)<=4096,'Supply 1–4096 sites')
    check(all(type(p) is dict and set(p)=={'el','x','y','z'} and type(p['el']) is str
              and re.fullmatch('[A-Z][a-z]?',p['el']) and all(type(p[k]) in (float,int) and
              abs(p[k])<=100000 for k in 'xyz') for p in atoms),'Expected element and Cartesian x, y, z in Å')
    labels=q.get('labels',['']*len(atoms))
    check(type(labels) is list and len(labels)==len(atoms) and all(type(k) is str and len(k)<=64 for k in labels),
          'Optional labels require one string per atom')
    tags=[(p['el'],l) for p,l in zip(atoms,labels)]
    catalog=dict.fromkeys(tags)
    lookup={t:i for i,t in enumerate(catalog)}
    types=np.array([lookup[t] for t in tags])
    f=np.array([[p[k] for k in 'xyz'] for p in atoms])@np.linalg.inv(a)%1.
    f[f==1.]=0.
    ops=operations(a,f,types,tol)
    ir,links,points,retained,possible=orbit_mesh(ops,np.array(mesh),np.array(shift),tr)
    try:
        ref=reference(cross,a,f,types,tol,ops,points,links,tr)
    except (ValueError,RuntimeError,AssertionError,np.linalg.LinAlgError) as e:
        if cross!='auto':raise
        ref=dict(status='error',backend='auto',message=str(e)[:250])
    warns=['Geometry only. Verify the Hamiltonian, spin order, isotope labels and applied fields before reducing a calculation.']
    if tr:warns.append('Time reversal assumed. Disable it for states that break this symmetry.')
    if len(retained)<possible:warns.append('Only the subgroup preserving the specified mesh and shift was used.')
    if ref['status']=='mismatch':warns.append('Independent check disagrees. Do not apply these weights before resolving the difference.')
    elif ref['status']!='matched':warns.append('No independent geometry verification in this run.')
    orbit=np.min([p for r,t,p,e,m in ops],axis=0)
    groups=[(np.flatnonzero(orbit==k)+1).tolist() for k in np.unique(orbit)]
    distinct=len({r.tobytes() for r,*_ in ops})
    summary=f'{len(ops)} operations · {len(groups)} site orbits · {len(points)} → {len(ir)} k points'
    return dict(kind='crystalSymmetry',format='aether.crystal-symmetry.v1',settings=q,
                summary=summary,engine='Aether · lattice isometries',warnings=warns,
                converged=ref['status'] not in ('mismatch','error'),verification=ref,
                pointGroup=ref.get('pointGroup') if ref['status']=='matched' else None,
                siteOrbits=groups,rotationCount=distinct,
                operations=[dict(rotation=r.tolist(),translation=t.tolist(),permutation=(p+1).tolist(),
                                 siteErrorA=e,metricErrorA=m) for r,t,p,e,m in ops],
                toleranceA=tol,mesh=mesh,shift=shift,timeReversal=tr,fullCount=len(points),
                reciprocalOperators=retained.tolist(),irreducibleK=ir,fullToIrreducible=links.tolist(),
                weightSum=math.fsum(v['weight'] for v in ir),
                chart=dict(xLabel='Irreducible point',yLabel='Multiplicity',x=list(range(1,len(ir)+1)),
                           series=[dict(label='Star',values=[r['multiplicity'] for r in ir])]),
                table=dict(columns=['Point','k₁','k₂','k₃','Multiplicity','Weight'],
                           rows=[[i+1,*r['k'],r['multiplicity'],r['weight']] for i,r in enumerate(ir)]),
                elapsedSeconds=time.perf_counter()-start)


if __name__=='__main__':
    try:print(json.dumps(calculate(json.loads(sys.stdin.buffer.read(2000000).decode('utf-8-sig'))),allow_nan=False))
    except (ValueError,TypeError) as e:
        print(str(e),file=sys.stderr)
        sys.exit(1)
