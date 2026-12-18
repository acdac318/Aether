"""Matched isotope studies. No fitted isotope scaling or experimental input."""
from pathlib import Path
import runpy
import numpy as np


def _local(name):
    return runpy.run_path(str(Path(__file__).with_name(name+'.py')))


def density_check(site):
    """Independently integrate the exported spherical Gaussian density in real space.

    Four Hermite nodes per dimension integrate each Gaussian pair through
    polynomial degree seven. Even d*d times a second moment has degree <=6.
    """
    basis=site['densityBasis']
    a=np.asarray(basis['exponents'],float)
    d=np.asarray(site['densityAO'],float)
    co=np.asarray(basis['coefficients'],float)
    if d.shape!=(len(a),len(a)) or co.shape!=(len(a),10) or not (a>0).all():
        raise ValueError('Invalid single-centre Gaussian density')
    t,w=np.polynomial.hermite.hermgauss(4)
    nodes=np.stack(np.meshgrid(t,t,t,indexing='ij'),axis=-1).reshape(-1,3)
    wt=np.einsum('i,j,k->ijk',w,w,w).ravel()
    i,j=np.triu_indices(len(a))
    scale=(a[i]+a[j])**-.5
    xyz=scale[:,None,None]*nodes
    x,y,z=xyz.transpose(2,0,1)
    poly=np.stack([np.ones_like(x),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z],axis=-1)
    pair=np.einsum('bni,bi->bn',poly,co[i])*np.einsum('bni,bi->bn',poly,co[j])
    mass=(np.where(i==j,d[i,j],d[i,j]+d[j,i])*scale**3)[:,None]*wt*pair
    norm=float(mass.sum())
    if not np.isfinite(norm) or abs(norm-1)>1.e-7:
        raise ValueError('Nuclear density is not normalized')
    xyz*=basis['bohrA']
    center=np.einsum('bn,bnk->k',mass,xyz)/norm
    delta=xyz-center
    cov=np.einsum('bn,bni,bnj->ij',mass,delta,delta)/norm
    widths=np.sqrt(np.maximum(0.,np.linalg.eigvalsh(cov)[::-1]))
    return dict(normError=abs(norm-1),offsetErrorA=float(np.linalg.norm(center-site['offsetA'])),
                covarianceErrorA2=float(np.max(abs(cov-site['covarianceA2']))),
                widthErrorA=float(np.max(abs(widths-site['principalAxes']['sigmaA']))))


def paired(job, *, anchor=None):
    """Replace exactly the requested quantum sites, keeping all other inputs fixed."""
    from copy import deepcopy
    calc=_local('theory')['calculate']
    if not job.get('nuclei') or not job['kind'].startswith('NEO-'):
        raise ValueError('Specify the NEO method and quantum sites')
    if job.get('optimizeNuclearBasis'):
        raise ValueError('Supply a common nuclear exponent recipe for both isotopes')
    if job['kind']=='NEO-DFT' and job.get('epc') not in ('none','mass-epc17-2'):
        raise ValueError('For D choose epc=none or explicitly opt into experimental mass-epc17-2')
    if anchor is not None and (type(anchor)!=int or not 1<=anchor<=len(job['atoms'])
                               or any(v['atom']==anchor for v in job['nuclei'])):
        raise ValueError('Use a one-based classical reference atom')
    out={'job':deepcopy(job),'anchor':anchor}
    for isotope in ['H','D']:
        s=deepcopy(job)
        for n in s['nuclei']:
            n['isotope']=isotope
        r=calc(s,advanced=True)
        if not r.get('converged'):
            raise ValueError('Paired study requires both states to converge')
        sites=[]
        for n in r['nuclei']:
            check=density_check(n)
            if max(check.values())>1.e-7:
                raise ValueError('Real-space nuclear moments disagree with AO integrals')
            row={k:n[k] for k in ('atom','centroidA','offsetA','covarianceA2','principalAxes','rmsA','densityAO','densityBasis')}
            row['quadrature']=check
            if anchor is not None:
                origin=np.array([r['atoms'][anchor-1][c] for c in 'xyz'])
                b=n['centroidA']-origin
                length=float(np.linalg.norm(b))
                if not length>1.e-10:
                    raise ValueError('Undefined bond direction')
                unit=b/length
                row.update(centroidDistanceA=length,bondSigmaA=float(np.sqrt(unit@n['covarianceA2']@unit)))
            sites.append(row)
        out[isotope]=dict(neoGeometry=r.get('neoGeometry'),maxGradientHaBohr=r.get('maxGradientHaBohr'),
                          energyHa=r['energyHa'],sites=sites,densityMethod=r.get('densityMethod',r['method']),
                          warnings=r.get('warnings',[]),atoms=r['atoms'])
    maps=[{v['atom']:v for v in out[i]['sites']} for i in ('H','D')]
    if maps[0].keys()!=maps[1].keys() or set(maps[0])!={s['atom'] for s in job['nuclei']}:
        raise ValueError('Inconsistent quantum site indices')
    out['DminusH']=[dict(atom=i,**{k:maps[1][i][k]-maps[0][i][k]
                     for k in ('rmsA','bondSigmaA','centroidDistanceA') if k in maps[0][i]}) for i in maps[0]]
    return out


def sensitivity(records, target_a, field='bondSigmaA'):
    """Track isotope differences AND individual isotopes, one basis axis at a time."""
    if field not in ('bondSigmaA','rmsA','centroidDistanceA') or not records:
        raise ValueError('Specify one supported observable and at least one pair')
    if type(target_a) not in (int,float) or not 0<target_a<np.inf:
        raise ValueError('A positive finite target in angstrom is required')
    changes=[]
    latest={}
    def extract(r):
        atoms=sorted(v['atom'] for v in r['job']['nuclei'])
        rows=[]
        for key in ('H','D'):
            m={x['atom']:x for x in r[key]['sites']}
            if sorted(m)!=atoms or any(field not in x for x in m.values()):
                raise ValueError('Check the quantum sites and reference atom')
            rows.append([m[i][field] for i in atoms])
        values=np.array(rows,dtype=float)
        if not np.isfinite(values).all():raise ValueError('Invalid paired measurement')
        return values
    previous=extract(records[0])
    for i,(a,b) in enumerate(zip(records,records[1:]),1):
        keys=set(a['job'])|set(b['job'])
        changed=[k for k in keys if a['job'].get(k)!=b['job'].get(k)]
        if a.get('anchor')!=b.get('anchor') or len(changed)!=1 or changed[0] not in ('basis','nuclearBasis'):
            raise ValueError('Change exactly one electronic or nuclear basis at a time')
        current=extract(b)
        h,d=current-previous
        error=float(np.max(abs(d-h)))
        absolute=float(np.max(abs(current-previous)))
        row=dict(level=i,axis=changed[0],maxShiftChangeA=error,maxIndividualChangeA=absolute,
                 withinSampledTarget=max(error,absolute)<=target_a)
        changes.append(row)
        latest[changed[0]]=row
        previous=current
    need=[k for k in ('basis','nuclearBasis') if not latest.get(k,{}).get('withinSampledTarget')]
    return dict(observable=field,targetA=target_a,changes=changes,refine=need,
                sampledStepsWithinTarget=not need,physicalConvergence='unresolved')


def scan(job, *, anchor, levels, target_a, field='bondSigmaA'):
    """Run the base pair and user-ordered refinements. Never infer a physical error bound."""
    current=dict(job)
    levels=list(levels)
    if any(not isinstance(v,dict) or len(v)!=1 or not set(v)<={'basis','nuclearBasis'}
           for v in levels):
        raise ValueError('Each level must name exactly one basis')
    records=[paired(current,anchor=anchor)]
    audit=sensitivity(records,target_a,field)
    for change in levels:
        current={**current,**change}
        records.append(paired(current,anchor=anchor))
        audit=sensitivity(records,target_a,field)
        if audit['sampledStepsWithinTarget']:break
    return dict(pairs=records,sensitivity=audit)


def projected_frequencies(coords, hessian, masses):
    """Signed harmonic wavenumbers from a Cartesian Hessian in atomic units."""
    from scipy.constants import physical_constants, atomic_mass, pi, c
    m=np.asarray(masses,float)
    if m.shape!=(len(coords),) or not np.all(m>0) or not np.all(np.isfinite(m)):
        raise ValueError('Use one positive mass in u for each atom')
    x=np.asarray(coords)-np.average(coords,axis=0,weights=m)
    rigid=np.array([np.broadcast_to(e,x.shape) for e in np.eye(3)]+[np.cross(e,x) for e in np.eye(3)])
    root=np.repeat(np.sqrt(m),3)
    _,s,v=np.linalg.svd(rigid.reshape(6,-1)*root,full_matrices=True)
    basis=v[np.count_nonzero(s>1.e-9):].T/root[:,None]
    cart=np.asarray(hessian).transpose(0,2,1,3).reshape(len(root),len(root))
    eig=np.linalg.eigvalsh(basis.T@((cart+cart.T)*.5)@basis)
    factor=np.sqrt(physical_constants['Hartree energy'][0]/atomic_mass)/(2*pi*c*100*physical_constants['Bohr radius'][0])
    return np.sign(eig)*np.sqrt(abs(eig))*factor


def harmonic_series(mf, masses):
    """One stationary clamped-nuclei reference, one Hessian, many mass sets."""
    from pyscf.hessian.thermo import harmonic_analysis
    if not mf.converged or not masses:
        raise ValueError('Supply a converged SCF solution and at least one mass set')
    h=mf.Hessian().kernel()
    answers={}
    for key,values in masses.items():
        wn=projected_frequencies(mf.mol.atom_coords(),h,values)
        ref=harmonic_analysis(mf.mol,h,mass=np.asarray(values),imaginary_freq=False)['freq_wavenumber']
        error=float(np.max(np.abs(ref-wn)))
        if not np.isfinite(error) or error>1.e-3:
            raise ValueError('Check translational and rotational projection')
        answers[key]=dict(wavenumbersCm=wn.tolist(),maxProjectionDifferenceCm=error,minimum=bool(np.all(wn>0)))
    return answers
