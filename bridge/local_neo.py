"""Periodic neighborhood extraction and isolated NEO-HF water fragments.

The repeat map is implicit. Only nearby periodic images are visited. A site
has one identity in the requested supercell, even near a periodic boundary.
"""
import itertools
import json
import math
import os
from pathlib import Path
import re
import runpy
import sys
import time

if __name__=='__main__':
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key]='1'

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _vector(v):
    return (isinstance(v,(list,tuple)) and len(v)==3 and
            all(type(t) in (float,int) and math.isfinite(t) and abs(t)<1e10 for t in v))


def _neighbors(atoms,cell,repeat,center,radius,whole,budget,check):
    """Bound lattice translations by Cauchy-Schwarz, then test in Cartesian Å."""
    n=len(atoms)
    require(n*320<budget,'Primitive structure exceeds the memory budget. Use bands.repeat for repeated structures.')
    r=np.empty((n,3))
    elements=[]
    for i,a in enumerate(atoms):
        if not i%8192:check()
        require(isinstance(a,dict) and isinstance(a.get('el'),str) and re.fullmatch('[A-Z][a-z]?',a['el'])
                and _vector([a.get(k) for k in 'xyz']),'Use element symbols and Cartesian site coordinates in Å')
        elements.append(a['el'])
        r[i]=a['x'],a['y'],a['z']
    if type(center) is int:
        require(1<=center<=math.prod(repeat)*n,'Center is a one-based atom index in the repeated cell')
        tile,atom=divmod(center-1,n)
        origin=r[atom]+np.asarray(np.unravel_index(tile,tuple(repeat)))@cell
    else:
        require(_vector(center),'Center must be an atom index or [x,y,z] in Å')
        origin=np.asarray(center,float)
    water=whole and set(elements)=={'O','H'} and elements.count('H')==2*elements.count('O')
    limit=1.25
    # Retain a halo for complete water molecules and for the nearest-oxygen
    # check, including competing oxygens outside the cut sphere.
    reach=radius+(3*limit if water else 0.)
    inv=np.linalg.inv(cell)
    bounds=reach*np.linalg.norm(inv,axis=0)
    rel=(r-origin)@inv
    initial=np.rint(-rel)
    require(np.max(abs(initial))<2**48 and np.max(bounds)<2**30,
            'Coordinates or lattice are numerically unsuitable for periodic images')
    shift=initial.astype(np.int64)
    rel+=shift
    # Bound temporary vectors by streaming a single image tile at a time.
    extents=np.floor(bounds+.5+1e-12).astype(int)
    tiles=math.prod(int(2*b+1) for b in extents)
    require(tiles*128<budget,'Requested radius spans too many periodic images for memoryMB')
    found=[]
    entries=0
    for ds in itertools.product(*(range(-i,i+1) for i in extents)):
        check()
        indices=np.flatnonzero(np.all(np.abs(rel+ds)<=bounds+1e-12,axis=1))
        if not len(indices):continue
        dr=(rel[indices]+ds)@cell
        distance=np.linalg.norm(dr,axis=1)
        keep=distance<=reach+1e-10
        if not np.any(keep):continue
        indices=indices[keep]
        offset=(shift[indices]+ds)%repeat
        ids=np.ravel_multi_index(tuple(offset.T),repeat)*n+indices+1
        entries+=len(indices)
        require(n*320+entries*2048<budget,
                'Too many sites or images inside clusterRadiusA for memoryMB')
        found.append((ids,dr[keep],distance[keep]))
    require(found,'No sites in the requested region')
    ids,dr,dist=[np.concatenate(col) for col in zip(*found)]
    symbols=np.asarray([elements[(i-1)%n] for i in ids])
    selected=np.flatnonzero(dist<=radius+1e-10)
    require(len(selected)>0,'No sites in clusterRadiusA')
    members={}
    if water:
        from scipy.spatial import cKDTree
        oxy=np.flatnonzero(symbols=='O')
        hyd=np.flatnonzero(symbols=='H')
        require(len(oxy)>0 and len(hyd)>0,'Cannot recover whole waters. Check the geometry.')
        tree=cKDTree(dr[oxy])
        lengths,near=tree.query(dr[hyd],k=2)
        owner={}
        bonded={}
        ambiguous=set()
        for h,o,d in zip(hyd,oxy[near[:,0]],lengths):
            if d[0]>limit:continue
            owner[h]=o
            bonded.setdefault(o,[]).append(h)
            if d[0]<.55 or abs(d[0]-d[1])<1e-6:ambiguous.add(h)
        for i in sorted(selected,key=lambda j:(dist[j],ids[j])):
            o=i if symbols[i]=='O' else owner.get(i)
            hh=bonded.get(o,[])
            require(o is not None and len(hh)==2 and not ambiguous.intersection(hh),
                    'Ambiguous water ownership. Check O–H distances or disable wholeWaters for geometric selection.')
            members.setdefault(ids[o],[o,*hh])
    else:
        for i in sorted(selected,key=lambda j:(dist[j],ids[j])):
            members.setdefault(ids[i],[i])
    picked=sorted(itertools.chain.from_iterable(members.values()),key=lambda i:ids[i])
    require(len(set(ids[picked]))==len(picked),
            'A hydrogen belongs to multiple images. Increase bands.repeat or inspect the water network.')
    if len(picked)>1:
        from scipy.spatial import cKDTree
        require(cKDTree(dr[picked]).query(dr[picked],k=2)[0][:,1].min()>.2,'Duplicate or overlapping cluster sites')
    return origin,ids[picked],symbols[picked],dr[picked]+origin,dist[picked],water,entries


def _energy(result,p,check):
    """Compute a neutral isolated fragment, with an explicit clamped control."""
    from pyscf import lib,gto,scf
    from pyscf.gto import basis
    require(result['wholeWaters'],'Finite local energy requires a complete neutral water cluster')
    n=result['quantumCount']
    require(n>0,'Choose at least one hydrogen for the isolated NEO-HF calculation')
    name=p['basis'].lower()
    require(re.fullmatch('[a-z0-9+*(),-]+',name) and name.replace('-','').replace(' ','') in basis.ALIAS,
            'Use an installed molecular basis name, e.g. sto-3g or 6-31g')
    available=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)
    require(p['cores']<=available,'Requested cores exceed current CPU allocation')
    neo=runpy.run_path(str(Path(__file__).with_name('multicomponent.py')))
    atoms=[(a['el'],[a[k] for k in 'xyz']) for a in result['clusterAtoms']]
    spec={'kind':'NEO-HF','maxCycle':p['maxCycles']}
    controls={}
    with lib.with_omp_threads(p['cores']):
        mol=gto.M(atom=atoms,basis=name,unit='Angstrom',verbose=0,max_memory=p['memoryMB'])
        neo['preflight'](mol,spec,n,p['memoryMB'])
        ref=scf.RHF(mol)
        ref.conv_tol=1e-11
        ref.max_cycle=p['maxCycles']
        ref.callback=lambda *_:check()
        ref.chkfile=None
        check()
        ref.kernel()
        require(ref.converged,'Clamped electronic SCF did not converge')
        embedding=p.get('embedding')
        if embedding is not None:
            solve=runpy.run_path(str(Path(__file__).with_name('neo_embedding.py')))['solve']
            controls['clamped']=solve(mol,ref,neo,dict(spec,nuclei=[]),embedding,check)
        indices={i:j for j,i in enumerate(result['clusterIndices'],1)}
        for label in ('H','D'):
            check()
            spec['nuclei']=[dict(atom=indices[i],isotope=label) for i in result['quantumIndices']]
            if embedding is not None:
                controls[label]=solve(mol,ref,neo,spec,embedding,check)
                continue
            row=neo['mean_field'](mol,ref,spec)
            require(row['converged'],'Local NEO-HF did not converge')
            controls[label]=dict(energyHa=row['energyHa'],cycles=len(row['trace']),
                                 finalResidual=row['trace'][-1]['nuclearResidual'])
            check()
    h,d=controls['H']['energyHa'],controls['D']['energyHa']
    result.update(method='Isolated NEO-HF',basis=name,nuclearBasis='PB4-D',converged=True,
                  clampedEnergyHa=float(ref.e_tot),hEnergyHa=h,dEnergyHa=d,
                  deltaEnergyMeV=(d-h)*1000*neo['EV'],controls=controls,
                  hCorrectionHa=float(h-ref.e_tot),dCorrectionHa=float(d-ref.e_tot))
    if embedding is not None:
        ec=controls['clamped']['energyHa']
        result.update(method='Embedded NEO-HF',clampedEnergyHa=ec,hCorrectionHa=h-ec,dCorrectionHa=d-ec,
                      embedding=embedding)
        result['warnings'][0]='Finite cluster in a specified external environment. Static environment self energy excluded. No periodic image sum.'
    result['warnings'].append('Finite water fragment only. The D−H total-energy difference is not a periodic gap or a reaction energy.')


def calculate(job):
    start=time.perf_counter()
    defaults=dict(wholeWaters=True,action='select',quantumRadiusA=2.,clusterRadiusA=4.,
                  basis='sto-3g',memoryMB=1024,cores=1,maxSeconds=600,maxCycles=80)
    require(isinstance(job,dict) and job.get('kind')=='localNEO' and
            not set(job)-set(defaults)-{'kind','bands','center','embedding'},'Invalid localNEO job or unknown setting')
    p={**defaults,**job}
    if 'embedding' in job:
        e=job['embedding']
        require(p['action']=='calculate' and isinstance(e,dict) and not set(e)-{'sites','fieldAU','maxIterations'}
                and type(e.get('maxIterations',40)) is int and e.get('maxIterations',40)>0,
                'Use embedding with calculate and supply sites, fieldAU or maxIterations')
    require(type(p['wholeWaters']) is bool and p['action'] in ('select','calculate') and isinstance(p['basis'],str),
            'Choose action select or calculate, and a boolean wholeWaters')
    for key,lo in (('cores',1),('memoryMB',256),('maxSeconds',1),('maxCycles',3)):
        require(type(p[key]) is int and lo<=p[key]<=sys.maxsize,'Invalid '+key)
    def check():
        if time.perf_counter()-start>p['maxSeconds']:raise TimeoutError('Local NEO exceeded maxSeconds')
    q,r=p['quantumRadiusA'],p['clusterRadiusA']
    require(all(type(v) in (float,int) and math.isfinite(v) for v in (q,r)) and 0<=q<=r and r>0,
            'Require 0 ≤ quantumRadiusA ≤ clusterRadiusA, with a positive cluster radius')
    b=p.get('bands')
    require(isinstance(b,dict) and not set(b)-{'atoms','cell','repeat'},'Supply only cell, atoms and optional repeat in bands')
    raw=b.get('cell')
    require(type(raw) is list and len(raw)==3 and all(_vector(x) for x in raw),'Use three lattice vectors in Å')
    cell=np.asarray(raw,float)
    require(np.linalg.det(cell)>1e-6 and np.linalg.cond(cell)<1e8,'Use a right-handed, nonsingular cell')
    repeat=b.get('repeat',[1,1,1])
    atoms=b.get('atoms')
    require(isinstance(atoms,list) and atoms,'Missing atoms')
    require(isinstance(repeat,list) and len(repeat)==3 and all(type(v) is int and v>0 for v in repeat)
            and len(atoms)*math.prod(repeat)<2**53,'Use three positive repeats within exact JSON indices')
    center,ids,symbols,xyz,dist,water,visited=_neighbors(atoms,cell,repeat,p.get('center'),r,p['wholeWaters'],
                                                       p['memoryMB']*1024**2,check)
    selected=ids[(symbols=='H')&(dist<=q+1e-10)].tolist()
    warnings=['Only the local region is extracted. No embedding field or environment energy is included.',
              'Membership can change discontinuously. Recheck selected indices across frames.']
    if not water:warnings.append('Geometric selection only. Inspect any bonds cut at the boundary.')
    if not selected:warnings.append('No hydrogen in the quantum radius.')
    out=dict(kind='localNEO',format='aether.local-neo.v1',action=p['action'],atomCount=len(atoms)*math.prod(repeat),
             clusterCount=len(ids),quantumCount=len(selected),clusterIndices=ids.tolist(),quantumIndices=selected,
             clusterAtoms=[dict(el=str(el),x=float(x),y=float(y),z=float(z)) for el,(x,y,z) in zip(symbols,xyz)],
             centerA=center.tolist(),wholeWaters=water,quantumRadiusA=q,clusterRadiusA=r,repeat=repeat,
             warnings=warnings,imagesVisited=visited)
    if p['action']=='calculate':_energy(out,p,check)
    check()
    out['elapsedSeconds']=time.perf_counter()-start
    return out


if __name__=='__main__':
    try:print(json.dumps(calculate(json.loads(sys.stdin.buffer.read().decode('utf-8-sig'))),allow_nan=False))
    except Exception as error:
        print(str(error),file=sys.stderr)
        sys.exit(1)
