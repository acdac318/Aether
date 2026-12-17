"""Aether solid properties. Pure JSON in and out, eV, angstrom and kelvin."""
import hashlib
import json
import math
import os
import re
import sys
import time
from collections import Counter

if __name__ == '__main__':
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key]='1'

import numpy as np

QE=1.602176634e-19
HBAR=6.62607015e-34/(2*np.pi*QE)  # eV s
KB=1.380649e-23/QE
MU_B=5.7883817982e-5  # eV/T
HA_EV=27.211386245981
INPUT_LIMIT=8*1024*1024


def check(ok, text):
    if not ok:
        raise ValueError(text)


def num(v, name, lo=-1e9, hi=1e9):
    check(type(v) in (float,int) and lo<=v<=hi, f'{name} must be finite and in [{lo}, {hi}]')
    return float(v)


def integer(v, name, lo, hi):
    check(type(v) is int and lo<=v<=hi,f'{name} must be an integer in [{lo}, {hi}]')
    return v


def triple(v, name, lo, hi):
    check(type(v) is list and len(v)==3, f'Specify three {name} components')
    return np.array([num(x,name,lo,hi) for x in v])


def schema(obj, allowed):
    check(type(obj) is dict, 'JSON object required')
    unknown=set(obj)-set(allowed.split())
    check(not unknown,'Unknown field(s) '+', '.join(sorted(unknown))[:200])


def envelope(task, summary, warnings, chart, columns, rows, **data):
    return dict(format='aether.solid-properties.v1',kind='solidProperties',task=task,
                summary=summary,warnings=warnings,chart=chart,table=dict(columns=columns,rows=rows),**data)


def plot(xlabel, ylabel, x, **series):
    return dict(xLabel=xlabel,yLabel=ylabel,x=list(x),
                series=[dict(label=k,values=list(v)) for k,v in series.items()])


def fermi(z):
    p=np.exp(-np.abs(z))
    return np.where(z>=0,p/(1+p),1/(1+p))


def _hr(text):
    """Standard Wannier90 hr.dat convention without wsvec pair translations."""
    check(type(text) is str and 0<len(text)<=4_000_000, 'Supply hrText up to 4,000,000 characters')
    lines=text.splitlines()
    check(len(lines)>=5, 'Incomplete Wannier90 hrText')
    n=integer(int(lines[1]),'num_wann',2,48)
    count=integer(int(lines[2]),'nrpts',1,8192)
    check(count*n*n<=85000, 'Reduce the Wannier Hamiltonian to at most 85,000 elements')
    degeneracies=[]
    start=3
    while start<len(lines) and len(degeneracies)<count:
        degeneracies.extend(map(int,lines[start].split()))
        start+=1
    check(len(degeneracies)==count and all(0<d<=99999 for d in degeneracies),'Invalid R degeneracies')
    lines=[x for x in lines[start:] if x.strip()]
    check(len(lines)==count*n*n,'Expected num_wann² × nrpts hopping lines')
    blocks={}
    for q,d in enumerate(degeneracies):
        h=np.full((n,n),np.nan,dtype=complex)
        R=None
        for line in lines[q*n*n:(q+1)*n*n]:
            fields=line.split()
            check(len(fields)==7,'Malformed Wannier90 hopping')
            v=tuple(map(int,fields[:3]))
            check(all(abs(x)<=10000 for x in v) and (R is None or v==R),'Invalid or mixed R block')
            R=v
            i,j=map(int,fields[3:5])
            check(1<=i<=n and 1<=j<=n and np.isnan(h[i-1,j-1]),'Duplicate or out-of-range hopping')
            re_part,im_part=[num(float(a.replace('D','E').replace('d','e')),'hopping',-1e5,1e5)
                             for a in fields[5:]]
            h[i-1,j-1]=complex(re_part,im_part)/d
        check(R not in blocks,'Repeated translation')
        blocks[R]=h
    for R,m in blocks.items():
        opposite=blocks.get(tuple(-x for x in R))
        check(opposite is not None and np.max(np.abs(opposite.conj().T-m))<1e-7,
              'Require Hermitian H(R) = H(−R)† including degeneracy weights')
    return np.array(list(blocks)),np.stack(list(blocks.values()))


def _interpolate(hr,k):
    R,h=hr
    nk,n=len(k),h.shape[-1]
    check(nk*len(R)*n*n<=70_000_000 and nk*n*n*n<70_000_000,
          'Reduce num_wann, translations or k mesh')
    for begin in range(0,nk,256):
        sl=slice(begin,begin+256)
        phase=np.exp(2j*np.pi*(k[sl]@R.T))
        yield sl,phase,(phase@h.reshape(len(R),-1)).reshape(-1,n,n)


def _eigen(hr, k, velocities=False):
    R,h=hr
    nk,n=len(k),h.shape[-1]
    check(nk*n*n<=6_000_000,'Reduce k-grid size or Wannier orbital count')
    e=np.empty((nk,n))
    out=np.empty((nk,n,3)) if velocities else np.empty((nk,n,n),complex)
    for sl,phase,matrix in _interpolate(hr,k):
        energy,v=np.linalg.eigh(matrix)
        e[sl]=energy
        if not velocities:
            out[sl]=v
        else:
            for a in range(3):
                dh=((2j*np.pi*R[:,a]*phase)@h.reshape(len(R),-1)).reshape(-1,n,n)
                out[sl,:,a]=np.sum(v.conj()*(dh@v),axis=1).real
    return e,out


def _qwz(k, mass, t):
    x,y=2*np.pi*k[:,:2].T
    h=np.empty((len(x),2,2),complex)
    h[:,0,0]=mass+t*(np.cos(x)+np.cos(y))
    h[:,1,1]=-h[:,0,0]
    h[:,0,1]=t*(np.sin(x)-1j*np.sin(y))
    h[:,1,0]=h[:,0,1].conj()
    return np.linalg.eigh(h)


def _flux(U):
    links=[]
    mins=[]
    for axis in (0,1):
        m=U.conj().swapaxes(-2,-1)@np.roll(U,-1,axis=axis)
        mins.append(float(np.linalg.svd(m,compute_uv=False).min()))
        links.append(np.linalg.slogdet(m)[0])
    x,y=links
    # A = i <u|d u>. Positive normal along k1 cross k2.
    phase=-np.angle(x*np.roll(y,-1,axis=0)*np.roll(x,-1,axis=1).conj()*y.conj())
    return phase,min(mins)


def _topology(s):
    schema(s,'model massEV hoppingEV hrText occupied grid planeKz')
    n=integer(s.get('grid',32),'grid',8,64)
    check(n%2==0,'Use an even grid to compare with the half mesh')
    z=num(s.get('planeKz',0),'planeKz',-1,1)
    ij=np.indices((n,n)).reshape(2,-1).T/n
    k=np.column_stack([ij,np.full(n*n,z)])
    model=s.get('model')
    if model=='qwz':
        check('hrText' not in s and 'occupied' not in s,'Remove Wannier fields for qwz')
        e,u=_qwz(k,num(s.get('massEV'),'massEV'),num(s.get('hoppingEV'),'hoppingEV',1e-8,1e4))
        occ=1
        warnings=['Two-band model on a 2D lattice. Independent of planeKz.']
    elif model=='wannier90':
        check('massEV' not in s and 'hoppingEV' not in s,'Remove QWZ parameters for Wannier90')
        hr=_hr(s.get('hrText'))
        occ=integer(s.get('occupied'),'occupied',1,hr[1].shape[-1]-1)
        e,u=_eigen(hr,k)
        warnings=['Periodic Wannier orbital gauge without wsvec or position matrices. Local curvature depends on embedding.']
    else:
        raise ValueError('Specify model qwz or wannier90')
    gap=float((e[:,occ]-e[:,occ-1]).min())
    indirect=float(e[:,occ].min()-e[:,occ-1].max())
    check(gap>1e-7,'Sampled direct gap closes. An isolated occupied subspace is required.')
    U=u[:,:,:occ].reshape(n,n,u.shape[1],occ)
    phi,smallest=_flux(U)
    coarse,coarse_s=_flux(U[::2,::2])
    check(smallest>1e-8,'Singular occupied-subspace overlap. Refine the mesh.')
    raw=float(phi.sum()/(2*np.pi))
    fine=round(raw)
    low=round(float(coarse.sum()/(2*np.pi))) if coarse_s>1e-8 else None
    peak=float(np.abs(phi).max())
    stable=low==fine and peak<np.pi*.8 and abs(raw-fine)<1e-6 and smallest>1e-3
    if not stable:
        warnings.append('Unresolved mesh. Check gap closures, overlap singularities and Berry phase branch cuts.')
    if indirect<=0:
        warnings.append('Indirect overlap. The band subspace is isolated at each sampled k but this plane is metallic.')
    warnings.append('Check denser grids and neighboring planes. A sampled gap can miss nodes.')
    chern=fine if stable else None
    slice_flux=phi.sum(axis=1)
    rows=[[float(i/n),float(v),float(v/(2*np.pi))] for i,v in enumerate(slice_flux)]
    chart=plot('k₁ (fractional)','Berry flux (rad)',[r[0] for r in rows],flux=slice_flux)
    return envelope('topology', f'C = {chern if stable else "unresolved"} · direct gap {gap:.6g} eV',
                    warnings,chart,['k₁','Flux (rad)','ΔC'],rows,
                    model=model,planeKz=z,grid=n,occupied=occ,directGapEV=gap,indirectGapEV=indirect,
                    chernNumber=chern,coarseChern=low,rawChern=raw,minimumOverlap=smallest,
                    maxPlaquettePhase=peak,berryFlux=phi.tolist(),berryCurvature=(phi*n*n).tolist(),
                    convention='A = i <u|du>, k1 then k2, curvature per fractional reciprocal area')


def _lattice(a):
    check(type(a) is list and len(a)==3,'Specify three Cartesian cell rows')
    cell=np.stack([triple(row,'cell (Å)',-1000,1000) for row in a])
    check(np.linalg.det(cell)>1e-4 and np.linalg.cond(cell)<1e5,'Expected a right-handed nonsingular cell')
    return cell


def _mesh(seq):
    check(type(seq) is list and len(seq)==3,'Expected uniform 3D mesh')
    mesh=tuple(integer(i,'mesh size',3,96) for i in seq)
    check(math.prod(mesh)<=262144,'At most 262144 transport k points')
    return mesh


def _from_bands(r):
    check(isinstance(r,dict) and r.get('format')=='aether.bands.v1' and r.get('converged') is True,
          'Supply a converged aether.bands.v1 result')
    mesh=_mesh(r.get('mesh'))
    rows=r.get('points')
    check(isinstance(rows,list) and len(rows)==math.prod(mesh),'Missing full-mesh band energies')
    spec=r.get('settings')
    check(isinstance(spec,dict) and spec.get('mesh')==r.get('mesh'),'Inconsistent settings mesh')
    cell=_lattice(spec.get('cell'))
    count=integer(len(rows[0]['energiesEV']),'bands',2,512)
    check(count*len(rows)<=300000,'Too many bands × k points')
    e=np.full(mesh+(count,),np.nan)
    for p in rows:
        loc=triple(p.get('k'),'fractional k',-1,1)*mesh
        idx=tuple(np.rint(loc).astype(int)%mesh)
        check(np.max(np.abs(loc-np.rint(loc)))<1e-6 and np.isnan(e[idx][0]),
              'Expected unique Γ-centered regular grid samples')
        v=p['energiesEV']
        check(isinstance(v,list) and len(v)==count,'Ragged band array')
        e[idx]=[num(x,'band energy',-1e6,1e6) for x in v]
    check(np.all(np.diff(e,axis=-1)>=-1e-10),'Sort band energies in ascending order')
    grad=np.stack([(np.roll(e,-1,axis=i)-np.roll(e,1,axis=i))*n/2 for i,n in enumerate(mesh)],axis=-1)
    return cell,e.reshape(-1,count),grad.reshape(-1,count,3),integer(r.get('edgeIndex'),'edgeIndex',1,count-1)


def _transport_input(s,warnings):
    common='tauFs temperaturesK chemicalPotentialEV dopingCm3 '
    if 'bands' in s:
        schema(s,common+'bands')
        cell,e,grad,edge=_from_bands(s['bands'])
        warnings.append('Centered differences of sorted mesh bands. Crossings can mix band labels. Path points excluded.')
        return cell,e,grad,edge,2,s['bands']['mesh'],'aether.bands.v1'
    mesh=_mesh(s.get('mesh'))
    coords=np.indices(mesh).reshape(3,-1).T/mesh
    if s.get('model')=='cubic':
        schema(s,common+'model mesh latticeA bandGapEV tElectronEV tHoleEV')
        cell=np.eye(3)*num(s.get('latticeA'),'latticeA',.1,100)
        t=np.stack([-triple(s.get('tHoleEV'),'tHoleEV',1e-5,1000),
                    triple(s.get('tElectronEV'),'tElectronEV',1e-5,1000)])
        gap=num(s.get('bandGapEV'),'bandGapEV',1e-6,1e4)
        e=2*(1-np.cos(2*np.pi*coords))@t.T+[-gap,0.]
        grad=4*np.pi*np.sin(2*np.pi*coords)[:,None,:]*t
        warnings.append('Illustrative two-band cosine model. The conduction minimum is at 0 eV.')
        return cell,e,grad,1,2,list(mesh),'cubic'
    schema(s,common+'model mesh cell hrText occupied spinDegeneracy')
    check(s.get('model')=='wannier90','Supply an Aether bands result, cubic model or Wannier90 model')
    cell=_lattice(s.get('cell'))
    hr=_hr(s.get('hrText'))
    edge=integer(s.get('occupied'),'occupied',1,hr[1].shape[-1]-1)
    g=integer(s.get('spinDegeneracy'),'spinDegeneracy',1,2)
    e,grad=_eigen(hr,coords,True)
    warnings.append('Wannier90 Hellmann–Feynman velocities. Verify degeneracies and orbital window. No wsvec translations.')
    return cell,e,grad,edge,g,list(mesh),'wannier90'


def _transport(s):
    warnings=['Constant relaxation time, independent bands, fixed lattice. Test τ, mesh convergence and omitted bands.']
    cell,e,grad,edge,spin,mesh,model=_transport_input(s,warnings)
    if min(mesh)<12:
        warnings.append('Very coarse transport sampling. Test a much denser full k mesh.')
    if np.min(np.diff(e,axis=1))<1e-6:
        warnings.append('Nearly degenerate bands. Individual velocities can be unreliable near crossings.')
    check(e.size<=600000,'At most 600000 energy samples')
    tau=num(s.get('tauFs'),'tauFs',1e-5,1e8)
    temps=s.get('temperaturesK')
    check(isinstance(temps,list) and 1<=len(temps)<=100,'Provide 1 to 100 temperatures')
    temps=[num(t,'temperatureK',1,5000) for t in temps]
    check(all(a<b for a,b in zip(temps,temps[1:])),'Use ascending distinct temperatures')
    check(not ('dopingCm3' in s and 'chemicalPotentialEV' in s),'Choose either fixed μ or fixed net doping')
    check(len(temps)*e.size*(60 if 'dopingCm3' in s else 1)<120_000_000,'Reduce temperature count or k mesh')
    weight=spin/(len(e)*np.linalg.det(cell)*1e-30)
    # q are fractional reciprocal coordinates. k_cart = q @ 2π A^{-T}.
    vel=(grad@cell)*(1e-10/(2*np.pi*HBAR))
    gap=float(e[:,edge:].min()-e[:,:edge].max())
    split=gap>1e-6 and not ('bands' in s and s['bands'].get('metallic'))
    if not split:
        warnings.append('Overlapping or touching bands. Carrier-resolved densities and mobilities withheld.')
    if 'dopingCm3' in s:
        check(split,'Doping mode requires an insulating reference')
        target=num(s['dopingCm3'],'dopingCm3',-1e26,1e26)*1e6/weight
        check(-len(e)*edge<target<len(e)*(e.shape[1]-edge),'Target charge exceeds the available states')
    else:
        ef=s.get('chemicalPotentialEV')
        if ef is None:
            check('bands' in s and 'chemicalPotentialEV' not in s,'Supply chemicalPotentialEV or dopingCm3')
            ef=s['bands']['fermiEV']
            warnings.append('Using the supplied mesh Fermi estimate as fixed chemical potential.')
        ef=num(ef,'chemicalPotentialEV',-1e6,1e6)
    records=[]
    rows=[]
    for T in temps:
        kt=KB*T
        if 'dopingCm3' in s:
            lo,hi=e.min()-80*kt,e.max()+80*kt
            for _ in range(60):
                ef=(lo+hi)/2
                n=fermi((e[:,edge:]-ef)/kt).sum()
                p=fermi((ef-e[:,:edge])/kt).sum()
                if n-p<target:
                    lo=ef
                else:
                    hi=ef
            ef=float((lo+hi)/2)
        if ef<e.min()-30*kt or ef>e.max()+30*kt:
            raise ValueError('Chemical potential outside the represented band window')
        z=(e-ef)/kt
        boltz=np.exp(-np.abs(z))
        df=boltz/(kt*(1+boltz)**2)
        # One factor q cancels when converting df/dE from 1/eV to 1/J.
        def sigma(sl):
            v=vel[:,sl,:].reshape(-1,3)
            return (v.T*df[:,sl].reshape(-1))@v*(QE*weight*tau*1e-15)
        conduction=sigma(slice(edge,None))
        valence=sigma(slice(None,edge))
        total=conduction+valence
        n=p=None
        mu_e=mu_h=None
        if split:
            n=float(fermi(z[:,edge:]).sum()*weight/1e6)
            p=float(fermi(-z[:,:edge]).sum()*weight/1e6)
            if n>1e-6:
                mu_e=(conduction/(QE*n*1e6)*1e4).tolist()
            if p>1e-6:
                mu_h=(valence/(QE*p*1e6)*1e4).tolist()
        mean=float(np.trace(total)/3)
        records.append(dict(temperatureK=T,chemicalPotentialEV=ef,conductivitySm=total.tolist(),
                            meanConductivitySm=mean,conductivityPerTauSI=(total/(tau*1e-15)).tolist(),
                            electronDensityCm3=n,holeDensityCm3=p,
                            electronMobilityCm2Vs=mu_e,holeMobilityCm2Vs=mu_h))
        rows.append([T,ef,*np.diag(total).tolist(),n,p,
                     float(np.trace(mu_e)/3) if mu_e else None,float(np.trace(mu_h)/3) if mu_h else None])
    chart=plot('T (K)','σ (S/m)',temps,**{v:[r[i+2] for r in rows] for i,v in enumerate(['xx','yy','zz'])})
    ref=min(records,key=lambda r:abs(r['temperatureK']-300))
    summary=f"σ̄ = {ref['meanConductivitySm']:.5g} S/m at {ref['temperatureK']:g} K · τ = {tau:g} fs"
    return envelope('transport',summary,warnings,chart,
                    ['T (K)','μ (eV)','σxx (S/m)','σyy (S/m)','σzz (S/m)','n (cm⁻³)','p (cm⁻³)',
                     'μ̄e (cm²/Vs)','μ̄h (cm²/Vs)'],rows,
                    tauFs=tau,mesh=mesh,spinDegeneracy=spin,source=model,meshGapEV=gap,records=records)


def _formation_from_bands(host, defect):
    def read(record):
        check(isinstance(record,dict) and record.get('format')=='aether.bands.v1' and record.get('converged') is True,
              'Both total energies must come from converged aether.bands.v1 results')
        settings=record['settings']
        check(isinstance(settings,dict) and settings.get('kind')=='bands','Missing calculation settings')
        atoms=settings['atoms']
        check(isinstance(atoms,list) and 1<=len(atoms)<=64,'Invalid crystal composition')
        _lattice(settings['cell'])
        settings={k:v for k,v in settings.items() if k not in
                  ('atoms','pdos','path','pathSteps','maxSeconds','maxCycles','cores','memoryMB')}
        settings.setdefault('integration','fft')
        check(set(settings)>={'cell','basis','pseudo','xc','precision','mesh'},'Incomplete numerical settings')
        for k in ('basis','pseudo','xc','mesh'):
            check(record[k]==settings[k], f'Inconsistent {k}')
        check(all(re.fullmatch('[A-Z][a-z]?',a['el']) for a in atoms),'Invalid element')
        key=(settings,record['engine'],record['fftMesh'])
        return num(record['energyHa'],'energyHa')*HA_EV,Counter(a['el'] for a in atoms),key
    a,old,condition=read(host)
    b,new,other=read(defect)
    check(condition==other,'Incompatible cell, mesh, functional, basis, grid, integration or engine')
    delta={k:new[k]-old[k] for k in sorted(old.keys()|new.keys()) if old[k]!=new[k]}
    return dict(hostEV=a,states=[dict(totalEV=b,charge=0)],deltaAtoms=delta)


def _defects(s):
    warnings=['Dilute-defect energy at the supplied chemical potentials. Check finite size, relaxation, competing phases and charge references.']
    if 'hostBands' in s:
        schema(s,'hostBands defectBands muEV')
        host=s['hostBands']
        auto=_formation_from_bands(host,s.get('defectBands'))
        s=dict(**auto,muEV=s['muEV'],gapEV=host['gapEV'],vbmEV=host['vbmEV'],fermiEV=0.)
        warnings.append('Neutral defect only. Composition and total energies read from matched Aether runs.')
    schema(s,'hostEV vbmEV gapEV fermiEV muEV deltaAtoms states illustrative')
    check(type(s.get('illustrative',False)) is bool,'Expected illustrative flag')
    if s.get('illustrative'):
        warnings.insert(0,'Illustrative energies only. Replace every reference and charge-state energy before use.')
    host=num(s.get('hostEV'),'hostEV')
    vbm=num(s.get('vbmEV'),'vbmEV')
    gap=num(s.get('gapEV'),'gapEV',0.,100)
    fermi_ev=num(s.get('fermiEV'),'fermiEV',0.,gap)
    delta=s.get('deltaAtoms')
    mu=s.get('muEV')
    check(isinstance(mu,dict) and isinstance(delta,dict) and set(mu)==set(delta) and len(mu)<=118,
          'muEV must contain exactly the species in deltaAtoms')
    exchange=0.
    for el,v in delta.items():
        check(re.fullmatch('[A-Z][a-z]?',el) and integer(v,'deltaAtoms',-1_000_000,1_000_000)!=0,
              'Species must use chemical symbols and nonzero changes')
        exchange+=v*num(mu[el],'muEV')
    states=s.get('states')
    check(isinstance(states,list) and 1<=len(states)<=21,'Supply 1 to 21 distinct defect charge states')
    intercepts={}
    for state in states:
        schema(state,'charge totalEV correctionEV alignmentEV')
        q=integer(state.get('charge'),'charge',-10,10)
        check(q not in intercepts,'Supply one lowest-energy structure per charge')
        check(not q or (gap>0 and {'correctionEV','alignmentEV'}<=set(state)),
              'Charged defects need a positive host gap and explicit correctionEV and alignmentEV')
        align=num(state.get('alignmentEV',0),'alignmentEV')
        check(q or not align,'Use zero alignment for the neutral state')
        corr=num(state.get('correctionEV',0),'correctionEV')
        intercepts[q]=num(state.get('totalEV'),'totalEV')-host-exchange+q*(vbm+align)+corr
    charges=sorted(intercepts,reverse=True)
    def energy(q,x):
        return intercepts[q]+q*x
    def stable(x):
        values={q:energy(q,x) for q in charges}
        return [q for q in charges if values[q]-min(values.values())<1e-8]
    crossings=[]
    for i,p in enumerate(charges):
        for q in charges[i+1:]:
            x=(intercepts[q]-intercepts[p])/(p-q)
            if 0<x<gap and {p,q}<=set(stable(x)) and not any(abs(x-t['levelEV'])<1e-9 for t in crossings):
                crossings.append(dict(levelEV=x,charges=stable(x)))
    crossings.sort(key=lambda t:t['levelEV'])
    x=sorted(set(np.linspace(0,gap,101).tolist()+[fermi_ev]+[t['levelEV'] for t in crossings]))
    chart=plot('EF − VBM (eV)','Formation energy (eV)',x,**{f'q {q:+d}':[energy(q,v) for v in x] for q in charges})
    rows=[[q,energy(q,0.),energy(q,fermi_ev),energy(q,gap),'yes' if q in stable(fermi_ev) else ''] for q in charges]
    emin=min(r[2] for r in rows)
    if any(min(r[1],r[3])<0 for r in rows):
        warnings.append('Negative formation energy in this window. Recheck chemical stability and dilute-defect assumptions.')
    levels=[dict(charge=q,interceptEV=intercepts[q],formationEV=energy(q,fermi_ev)) for q in charges]
    return envelope('defects',f'{emin:.5g} eV at EF − VBM = {fermi_ev:g} eV · q = '+', '.join(map(str,stable(fermi_ev))),
                    warnings,chart,['q','VBM (eV)','At EF (eV)','CBM (eV)','Stable at EF'],rows,
                    deltaAtoms=delta,reservoirEV=exchange,defects=levels,transitionLevels=crossings,
                    minimumEV=emin,stableCharges=stable(fermi_ev),fermiEV=fermi_ev)


def _angular():
    sigma=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
    L=np.zeros((3,3,3),complex)
    for i in range(3):
        L[i,(i+1)%3,(i+2)%3]=-1j
        L[i,(i+2)%3,(i+1)%3]=1j
    return (sum(np.kron(L[i],sigma[i]) for i in range(3))/2,
            np.kron(np.eye(3),sigma[2]),np.kron(L[2],np.eye(2)))


def _magnetism(s):
    common='model socEV stonerEV fieldT temperatureK grid electrons '
    model=s.get('model')
    check(model in ('p-shell','wannier-p'),'Expected p-shell or wannier-p')
    schema(s,common+('sigmaEV piEV' if model=='p-shell' else 'hrText orbitalOrder'))
    n=integer(s.get('grid',10),'grid',3,14)
    T=num(s.get('temperatureK'),'temperatureK',1,5000)
    kt=KB*T
    I=num(s.get('stonerEV'),'stonerEV',0.,100)
    soc=num(s.get('socEV'),'socEV',-100,100)
    B=num(s.get('fieldT',0),'fieldT',-1000,1000)
    target=num(s.get('electrons'),'electrons',.01,5.99)
    sigma=num(s.get('sigmaEV',.5),'sigmaEV',-100,100)
    pi=num(s.get('piEV',-.1),'piEV',-100,100)
    ls,sz,lz=_angular()
    onsite=soc*ls+MU_B*B*(lz+sz)
    if model=='wannier-p':
        check(s.get('orbitalOrder')==['px','py','pz'],'Confirm a single unsplit real px, py, pz basis in the same Cartesian axes')
        hr=_hr(s.get('hrText'))
        check(hr[1].shape[-1]==3 and np.max(np.abs(hr[1].imag))<1e-8,
              'Use exactly three real spin-independent p orbitals before exchange or SOC')
    def h0(k):
        if model=='wannier-p':
            p=np.concatenate([matrix for _,_,matrix in _interpolate(hr,k)])
            return np.kron(p,np.eye(2))+onsite
        c=2*np.cos(2*np.pi*k)
        diag=(sigma-pi)*c+pi*c.sum(axis=1,keepdims=True)
        return np.repeat(diag,2,axis=1)[:,:,None]*np.eye(6)+onsite
    k=np.indices((n,n,n)).reshape(3,-1).T/n
    h=h0(k)
    def solve(m):
        e,u=np.linalg.eigh(h-.5*I*m*sz)
        lo,hi=e.min()-80*kt,e.max()+80*kt
        for _ in range(55):
            mu=(hi+lo)/2
            occ=fermi((e-mu)/kt)
            if occ.sum()/len(k)<target:
                lo=mu
            else:
                hi=mu
        occupation=float(occ.sum()/len(k))
        check(abs(occupation-target)<1e-8,'Magnetic filling failed')
        w=(u*occ[:,None,:])@u.swapaxes(1,2).conj()
        density=w.mean(axis=0)
        new_m=float(np.trace(density@sz).real)
        orbital=float(np.trace(density@lz).real)
        free=float(-kt*np.logaddexp(0,(mu-e)/kt).sum()/len(k)+mu*target+I*m*m/4)
        return dict(spinPolarization=new_m,spinMomentMuB=-new_m,orbitalMomentMuB=-orbital,
                    totalMomentMuB=-new_m-orbital,freeEnergyEV=free,chemicalPotentialEV=float(mu),
                    filling=occupation,residual=abs(new_m-m))
    # Independent paramagnetic and saturated initial states. Retain all residuals.
    bound=min(target,6.-target)
    attempts=[]
    for seed in ([0.,bound,-bound] if I else [0.]):
        m=seed
        for step in range(90):
            ans=solve(m)
            if ans['residual']<1e-7:
                break
            m=.25*m+.75*ans['spinPolarization'] if I else ans['spinPolarization']
        attempts.append(dict(ans,iterations=step+1,seed=seed,converged=ans['residual']<1e-7))
    valid=[a for a in attempts if a['converged']]
    check(valid,'No converged p-shell solution. Check mesh and temperature.')
    # Tie break toward positive electron spin polarization for a zero-field pair.
    chosen=max([a for a in valid if a['freeEnergyEV']<=min(b['freeEnergyEV'] for b in valid)+1e-10],
               key=lambda a:a['spinPolarization'])
    splitting=I*chosen['spinPolarization']
    vertices=np.array([[0,0,0],[.5,0,0],[.5,.5,0],[0,0,0],[.5,.5,.5]])
    coords=np.concatenate([np.linspace(u,v,24,endpoint=False) for u,v in zip(vertices,vertices[1:])]+[vertices[-1:]])
    energies,vectors=np.linalg.eigh(h0(coords)-.5*splitting*sz)
    spin=(vectors.conj()*(sz@vectors)).sum(axis=1).real
    energies-=chosen['chemicalPotentialEV']
    x=np.r_[0,np.cumsum(np.linalg.norm(np.diff(coords,axis=0),axis=1))]
    names=['Γ','X','M','Γ','R'] if model=='p-shell' else ['Γ','½b₁','½(b₁+b₂)','Γ','½(b₁+b₂+b₃)']
    title='Γ – X – M – Γ – R (2π/a)' if model=='p-shell' else 'Reciprocal path (fractional)'
    chart=plot(title,'E − μ (eV)',x,**{f'Band {i+1}':v for i,v in enumerate(energies.T)})
    rows=[[a['seed'],a['spinMomentMuB'],a['orbitalMomentMuB'],a['freeEnergyEV'],a['iterations'],a['residual'],
           'yes' if a['converged'] else 'no'] for a in attempts]
    warnings=[('Simple cubic p-shell model' if model=='p-shell' else 'Wannier p shell (check unrotated Cartesian orbital convention and any omitted wsvec shifts)')+
              ' with onsite L·S, z-only Stoner mean field and local Zeeman coupling.',
              'Moments are per lattice site. A restricted seed scan does not identify a unique magnetic ground state.',
              'At band degeneracies the reported spin projection depends on the eigenbasis.']
    if len(valid)!=len(attempts):
        warnings.append('Some magnetic branches failed to converge and were excluded.')
    if B==0 and abs(splitting)>1e-6:
        warnings.append('At zero field, the opposite magnetization direction is degenerate.')
    return envelope('magnetism',f"Mᶻ = {chosen['totalMomentMuB']:.5g} μB/site · λ = {soc:g} eV",
                    warnings,chart,['Seed','Spin (μB)','Orbital (μB)','Free energy (eV)','Cycles','Residual','Converged'],
                    rows,model=model,temperatureK=T,grid=n,exchangeEV=splitting,selected=chosen,branches=attempts,
                    path=coords.tolist(),vertices=names,spinZPauli=spin.tolist())


ROUTES={'magnetism':_magnetism,'defects':_defects,'transport':_transport,'topology':_topology}


def calculate(job):
    started=time.perf_counter()
    check(type(job) is dict and job.get('kind')=='solidProperties','Expected kind=solidProperties')
    task=job.get('task')
    check(type(task) is str and task in ROUTES,'Choose magnetism, defects, transport or topology')
    encoded=json.dumps(job,allow_nan=False,sort_keys=True,separators=(',',':')).encode('utf-8')
    check(len(encoded)<=INPUT_LIMIT,'Maximum input size is 8 MiB')
    try:
        answer=ROUTES[task]({k:v for k,v in job.items() if k not in ('kind','task')})
    except (KeyError,TypeError,IndexError) as err:
        raise ValueError(f'Incomplete {task} input. Check field {err}') from err
    answer['inputSHA256']=hashlib.sha256(encoded).hexdigest()
    answer['elapsedSeconds']=time.perf_counter()-started
    answer['numpyVersion']=np.__version__
    return answer


if __name__=='__main__':
    try:
        raw=sys.stdin.buffer.read(INPUT_LIMIT+1)
        check(len(raw)<=INPUT_LIMIT,'Maximum input size is 8 MiB')
        print(json.dumps(calculate(json.loads(raw.decode('utf-8-sig'))),allow_nan=False,separators=(',',':')))
    except Exception as exc:
        print(json.dumps({'error':str(exc)[:400]}))
        sys.exit(1)
