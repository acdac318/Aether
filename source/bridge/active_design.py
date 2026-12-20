"""Resource-aware active-space screening on one restricted HF reference."""
from pathlib import Path
import runpy
import math


def calculate(job):
    import numpy as np
    from pyscf import lib
    if job.get('kind')!='activeSpace' or set(job)-{'kind','atoms','labels','thresholds','methods','basis','charge',
            'toleranceHa','cores','memoryMB','maxSeconds'}:
        raise ValueError('Provide an activeSpace request with atoms and labels')
    mem=job.get('memoryMB',1024)
    cores=job.get('cores',1)
    tol=job.get('toleranceHa',1.e-4)
    if type(mem)!=int or mem<1 or type(cores)!=int or cores<1 or type(tol) not in (int,float) or not math.isfinite(tol) or tol<0:
        raise ValueError('Check budget or tolerance')
    api=runpy.run_path(str(Path(__file__).with_name('electronic.py')))
    cas=runpy.run_path(str(Path(__file__).with_name('cas_resources.py')))
    mol=api['Molecule'](job['atoms'],charge=job.get('charge',0),basis=job.get('basis','sto-3g'))
    with lib.with_omp_threads(cores):
        states=mol.search_electronic_states(multiplicities=[1],initial_guesses='minao',stability=True)
        if not states.scfs:raise ValueError('RHF reference failed. Check geometry, spin and basis.')
        spaces=states.suggest_active_spaces(job['labels'],methods=job.get('methods',['AVAS','DMET-CAS']),
                                             thresholds=job.get('thresholds',[.05,.2,.4]))
        mf=spaces.mf.copy()
        mf.max_memory=mem
        s=mf.get_ovlp()
        accepted=[]
        solved={}
        reused=0
        for i,mo in spaces.orbitals.items():
            r=spaces.rows[i]
            n,e=r['orbitals'],r['electrons']
            try:
                r['resources']=cas['estimate'](n,e,0,mem,nao=mf.mol.nao_nr())
            except ValueError as exc:
                r.update(error=str(exc),alternatives=['DMRG','SHCI'])
                continue
            try:
                # AVAS/DMET thresholds may yield bit-identical canonical MOs.
                # Reuse only from this RHF instance with the same core, active
                # size, electronic sector and ordered coefficient matrix.
                cache_key=(n,e,r['core'],mo.shape,mo.dtype.str)
                source=next((k for k in solved.get(cache_key,[])
                             if np.array_equal(mo,spaces.orbitals[k])),None)
                if source is not None:
                    from copy import deepcopy
                    for key in ('solver','energyHa','naturalOccupations','spinSquare','orbitalEntropyNats'):
                        r[key]=deepcopy(spaces.rows[source][key])
                    r['reusedCandidateIndex']=source
                    accepted.append(i)
                    reused+=1
                    continue
                solver,row=cas['solve'](mf,n,e,[],mode='casci',conv_tol=1.e-10,max_cycle=120,initial_mo=mo)
                # The reference and checked CI root are singlets. Entropies refer to the projected MO basis.
                one,two=solver.fcisolver.make_rdm12(solver.ci,n,solver.nelecas)
                entropy=[]
                for j,occ in enumerate(np.diag(one)):
                    d=two[j,j,j,j]*.5
                    p=np.array([1-occ+d,occ/2-d,occ/2-d,d])
                    if not np.all(np.isfinite(p)) or p.min() < -1.e-7 or p.max()>1+1.e-7:
                        raise ValueError('Invalid single-orbital density')
                    p=np.clip(p,0,1)
                    entropy.append(float(-p[p>0]@np.log(p[p>0])))
                r.update(solver='CASCI',energyHa=row['energy'],naturalOccupations=row['occupations'],
                         spinSquare=row['spinSquare'],orbitalEntropyNats=entropy)
                accepted.append(i)
                solved.setdefault(cache_key,[]).append(i)
            except (ValueError,RuntimeError,MemoryError,np.linalg.LinAlgError) as exc:
                r['error']=str(exc)
        def contains(a,b):
            return a.shape[1]>=b.shape[1] and np.linalg.norm(b.T@s@a@(a.T@s@b)-np.eye(b.shape[1]))<1.e-7
        checks=[]
        for i in accepted:
            for j in accepted:
                a,b=spaces.rows[i],spaces.rows[j]
                if a['determinants']>=b['determinants']:continue
                ia,ib=a['core'],b['core']
                ma,mb=spaces.orbitals[i],spaces.orbitals[j]
                if not (contains(ma[:,:ia],mb[:,:ib]) and
                        contains(mb[:,:ib+b['orbitals']],ma[:,:ia+a['orbitals']])):continue
                diff=b['energyHa']-a['energyHa']
                checks.append(dict(smaller=i,larger=j,changeHa=diff,withinTolerance=abs(diff)<=tol and diff<=1.e-7))
        suitable=[i for i in accepted if any(c['smaller']==i for c in checks) and
                  all(c['withinTolerance'] for c in checks if c['smaller']==i)]
        rec=min(suitable,key=lambda i:spaces.rows[i]['determinants'],default=None)
        warnings=['Restricted singlet screening. Inspect orbital character, other roots and target observables.',
                  'Natural occupations and projected-orbital entropies use different orbital bases.']
        if states.rows[0].get('internallyStable') is not True:
            warnings.append('Internal RHF stability was not established.')
            rec=None
        if states.rows[0].get('externallyStable') is not True:
            warnings.append('Check spin symmetry breaking before interpreting this singlet.')
        if rec is None:warnings.append('No resolved recommendation. Enlarge the space or test other labels.')
        return dict(kind='activeSpace',format='aether.active-space.v1',reference=states.report(),
                    candidates=spaces.rows,comparisons=checks,converged=bool(accepted),toleranceHa=tol,
                    reusedCandidates=reused,successfulSolves=len(accepted)-reused,recommendedIndex=rec,warnings=warnings)

