"""Local NEO-HF density moments transferred to a periodic KS gap average.
Exploratory cubature, not a periodic multicomponent SCF or a quasiparticle energy.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
from copy import deepcopy
import sys, json, runpy, hashlib, time
import numpy as np
root=Path(__file__).resolve().parents[1]
bulk=runpy.run_path(str(root/'bridge/bands.py'))['calculate']
cluster=runpy.run_path(str(root/'bridge/theory.py'))['calculate']

def moments(site,n=55):
    b=site['densityBasis']
    # Cartesian-polynomial coefficients and exponents in atomic units.
    r=np.linspace(-.75,.75,n)/b['bohrA']
    q=np.stack(np.meshgrid(r,r,r,indexing='ij'),axis=-1).reshape(-1,3)
    x,y,z=q.T
    phi=np.column_stack([np.ones_like(x),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z])@np.array(b['coefficients']).T
    phi*=np.exp(-np.sum(q*q,axis=1)[:,None]*np.array(b['exponents']))
    p=np.sum((phi@np.array(site['densityAO']))*phi,axis=1)*(r[1]-r[0])**3
    if abs(p.sum()-1)>2e-5 or p.min() < -1e-8:raise ValueError('Check integration region or nuclear density')
    q*=b['bohrA']
    mu=np.average(q,axis=0,weights=p)
    cov=(q-mu).T@((q-mu)*(p/p.sum())[:,None])
    if abs(np.sqrt(np.trace(cov))-site['rmsA'])>1e-4:raise ValueError('Inconsistent nuclear width')
    return mu,cov

def sigma_points(mu,cov):
    axes=np.linalg.cholesky(cov*3).T
    return np.vstack([mu+axes,mu-axes])

def displacement(args):
    spec,j,v=args
    job=deepcopy(spec)
    atom=job['atoms'][j-1]
    for i,k in enumerate('xyz'):atom[k]+=float(v[i])
    r=bulk(job)
    if r['metallic'] or not r['converged']:raise ValueError('Insulator required for all sampled geometries')
    print(f"Converged {list(v)} {r['gapEV']:.9f} eV in {r['elapsedSeconds']:.1f} s",file=sys.stderr,flush=True)
    return dict(offsetA=list(v),gapEV=r['gapEV'],directGapEV=r['directGapEV'],vbmK=r['vbmK'],cbmK=r['cbmK'],warnings=r['warnings'],engine=r['engine'],cycles=r['cycles'],fftMesh=r['fftMesh'],elapsedSeconds=r['elapsedSeconds'])

def run(s,workers=1):
    if type(workers)!=int or not 1<=workers<=6:raise ValueError('Use 1–6 independent workers')
    if set(s)!={'bulk','cluster','site'}:raise ValueError('Specify bulk, cluster and one site')
    j=s['site']
    if type(j)!=int or j<1:raise ValueError('One-based site required')
    model=s['cluster']
    if set(model)-{'atoms','basis','charge','nuclearBasis'}:raise ValueError('Use a fixed cluster geometry')
    atoms=model['atoms']
    if atoms[:len(s['bulk']['atoms'])]!=s['bulk']['atoms'] or j>len(s['bulk']['atoms']) or atoms[j-1]['el']!='H':
        raise ValueError('Match cell orientation, atoms and order at the start of the cluster')
    t0=time.perf_counter()
    out=dict(format='aether.isotope-gap-probe.v1',input=s,workers=workers,static=displacement((s['bulk'],j,[0.,0.,0.])) ,
             sources={f:hashlib.sha256((root/'bridge'/f).read_bytes()).hexdigest() for f in ('bands.py','multicomponent.py','theory.py')},
             model='Finite-cluster NEO-HF means and covariances, six equal-weight displacements per isotope on a replicated site in periodic KS calculations.',
             limitations=['No periodic NEO self-consistency or phonon correlations. No thermally excited nuclei.',
                          'The cluster and solid differ. Test cluster size, basis, k-mesh and higher moments. No accuracy claim.'])
    for k in ('H','D'):
        r=cluster(dict(model,kind='NEO-HF',method='rhf',cores=1,memoryMB=1024,nuclei=[dict(atom=j,isotope=k)]),True)
        mu,cov=moments(r['nuclei'][0])
        jobs=[(s['bulk'],j,v.tolist()) for v in sigma_points(mu,cov)]
        if workers==1:samples=list(map(displacement,jobs))
        else:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=workers) as pool:
                samples=list(pool.map(displacement,jobs))
        out[k]=dict(meanOffsetA=mu.tolist(),covarianceA2=cov.tolist(),samples=samples,
                    meanGapEV=float(np.mean([x['gapEV'] for x in samples])),
                    edgeSwitch=len({str([x['vbmK'],x['cbmK']]) for x in samples})>1)
    out['deltaGapDminusHEV']=out['D']['meanGapEV']-out['H']['meanGapEV']
    out['seconds']=time.perf_counter()-t0
    return out

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--workers',type=int,default=1,help='Independent jobs. Each uses the requested bulk cores and memory.')
    args=parser.parse_args()
    data=run(json.loads(args.input.read_text(encoding='utf-8-sig')),args.workers)
    print(json.dumps(data,allow_nan=False,indent=2))
