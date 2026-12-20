"""Variational J=0 spectra in two radial coordinates and their included angle.

Sine DVR on a rectangular domain. The wavefunction absorbs r1*r2*sqrt(sin(theta)).
No experimental energies, frequencies or scaling factors enter the calculation.
"""
from pathlib import Path
import numpy as np
from scipy.constants import physical_constants as pc
from scipy.fft import dst
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.optimize import minimize
from functools import lru_cache
import json,sys,runpy,time

grid=runpy.run_path(str(Path(__file__).with_name("water_surface.py")))
features=grid['features']
BOHR=pc['Bohr radius'][0]*1.e10
CM=pc['hartree-inverse meter relationship'][0]/100
MASS=pc['atomic mass constant'][0]/pc['electron mass'][0]


@lru_cache(maxsize=2)
def read_surface(folder):
    count=len(grid['powers'](8))+89
    samples=[json.loads((folder/f'{i:03}.json').read_text()) for i in range(count)]
    for i,s in enumerate(samples):
        if (('mp5' in s)!=('mp5' in samples[0]) or not np.isfinite([s[k] for k in ('ccsd','triples','hfT','hfQ','mpT','mpQ')]).all()):
            raise ValueError('Incomplete or inconsistent energy records')
        if s['index']!=i or not np.allclose(grid['coordinates'](np.array(s['x'])),s['coordinates'],atol=1.e-12,rtol=0):
            raise ValueError('Unmatched surface')
    return samples


def fit(folder, degree=8, method='composite', addition=None):
    samples=read_surface(folder)
    x=np.array([s['x'] for s in samples])
    def col(n):return np.array([s[n] for s in samples])
    cc=col('ccsd')+col('triples')
    q=cc+col('hfQ')-col('hfT')+col('mpQ')-col('mpT')
    methods={'cc':cc,'q':q,'composite':q+(col('mpQ')-col('mpT'))*27/37}
    if 'mp5' in samples[0]:
        five=cc+col('hf5')-col('hfT')+col('mp5')-col('mpT')
        methods.update(five=five,limit=five+(col('mp5')-col('mpQ'))*64/61)
    energy=methods[method]
    if addition is not None:
        if np.shape(addition)!=energy.shape or not np.isfinite(addition).all():
            raise ValueError('Expected a finite contribution per geometry')
        energy=energy+addition
    energy-=energy[0]
    design=features(x,degree)
    train=len(x)-24
    w=(1.+np.sum(x[:train]**2,axis=1)*4)**-2
    coef,_,rank,_=np.linalg.lstsq(design[:train]*w[:,None],energy[:train]*w,rcond=None)
    if rank!=design.shape[1]:raise ValueError('Rank deficient PES')
    errors=(design@coef-energy)[train:]*CM
    def surface(r,s,t):
        a,b,c=np.broadcast_arrays(r,s,t)
        x=(1-np.exp(-2.1*(np.stack([a.ravel(),b.ravel()],axis=1)-.96)))/.4
        values=features(np.column_stack([x,(c.ravel()-np.deg2rad(104.5))/.6]),degree)@coef
        return values.reshape(a.shape)
    return surface,dict(degree=degree,method=method,points=train,heldOut=len(errors),
                  validationRMSECm=float(np.sqrt(np.mean(errors**2))),maxResidualCm=float(max(abs(errors))))


def sine(n,a,b):
    k=np.arange(1,n+1,dtype=float)
    length=b-a
    u=dst(np.eye(n),type=1,norm='ortho')
    i,j=k[:,None],k[None,:]
    d=np.divide(4*i*j,length*(i*i-j*j),where=(i+j)%2==1,out=np.zeros((n,n)))
    return a+k*length/(n+1),u@d@u.T,(u*(np.pi*k/length)**2)@u.T


def apply(matrix,x,axis):
    return np.moveaxis(np.tensordot(matrix,x,axes=(1,axis)),0,axis)


def hamiltonian(surface,iso,n,na,box,*,masses=None):
    r,dr,kr=sine(n,box[0]/BOHR,box[1]/BOHR)
    t,dt,kt=sine(na,*np.deg2rad(box[2:]))
    r1,r2=r[:,None,None],r[None,:,None]
    cost=np.cos(t)
    sint=np.sin(t)
    # Bilinear kinetic form in the transformed volume element.
    # Symmetrizing the angular operator cancels the mixed scalar terms.
    mo,mx=masses if masses is not None else (15.99491462*MASS,{'H':1.00782503,'D':2.01410178}[iso]*MASS)
    im=1/mo
    mu=im+1/mx
    gt=mu*(r1**-2+r2**-2)-2*im*cost/(r1*r2)
    hmix=.5*(sint[:,None]+sint[None,:])*dt
    v=surface(r1*BOHR,r2*BOHR,t)
    if v.min() < -.01:raise ValueError('Unphysical extrapolation in chosen box')
    v-=gt*(.25+.125*(cost/sint)**2)
    def op(flat):
        x=flat.reshape(v.shape)
        y=v*x+.5*mu*(apply(kr,x,0)+apply(kr,x,1))
        y+=.25*(gt*apply(kt,x,2)+apply(kt,gt*x,2))
        dx=apply(dr,x,0)
        y+=im*(apply(hmix,dx/r2+apply(dr,x,1)/r1,2)-cost*apply(dr,dx,1))
        return y.ravel()
    h=LinearOperator((v.size,v.size),matvec=op,dtype=float)
    return h,r1,r2,t,v.shape


def solve(surface,iso,n=20,na=26,box=(.63,1.46,53.,159.),*,masses=None):
    start=time.perf_counter()
    h,r1,r2,t,shape=hamiltonian(surface,iso,n,na,box,masses=masses)
    init=np.random.default_rng(159).normal(size=h.shape[0])
    e,q=eigsh(h,k=5,which='SA',tol=1.e-11,v0=init)
    residual=max(np.linalg.norm(h@x-a*x) for x,a in zip(q.T,e))
    if residual>1.e-9:raise ValueError('Ritz residual')
    # Identify fundamentals from transition coordinate overlaps, not energy rank.
    modes=[np.broadcast_to(t,shape),r1+r2,r1-r2]
    overlaps=[]
    for vec in modes:
        a=np.broadcast_to(vec,shape).ravel()*q[:,0]
        a-=q[:,0]*(a@q[:,0])
        overlaps.append((q[:,1:].T@a)**2/(a@a))
    selected=np.argmax(overlaps,axis=1)
    if len(set(selected))<3 or np.min(np.max(overlaps,axis=1))<.45:raise ValueError('Ambiguous assignments')
    return dict(isotope=iso,dvr=[n,n,na],box=list(box),energiesCm=((e-e[0])*CM).tolist(),
            fundamentalsCm=((e[1+selected]-e[0])*CM).tolist(),strengths=np.max(overlaps,axis=1).tolist(),
            residualHa=float(residual),seconds=time.perf_counter()-start)


def harmonic(surface,iso):
    x=minimize(lambda x:float(surface(*x)),[.96,.96,np.deg2rad(104.5)],method='BFGS',tol=1.e-9).x
    a,b,t=x
    im=1/(15.99491462*MASS)
    mu=im+1/({'H':1.00782503,'D':2.01410178}[iso]*MASS)
    c=im*np.cos(t)
    s=-im*np.sin(t)
    a,b=a/BOHR,b/BOHR
    G=np.array([[mu,c,s/b],[c,mu,s/a],[s/b,s/a,mu*(a**-2+b**-2)-2*c/a/b]])
    def hessian(step):
        inc=np.diag([BOHR,BOHR,1.])*step
        return np.array([[(surface(*(x+i+j))-surface(*(x+i-j))-surface(*(x-i+j))+surface(*(x-i-j)))/(4*step**2)
                          for j in inc] for i in inc])
    F=(4*hessian(.0005)-hessian(.001))/3
    L=np.linalg.cholesky(G)
    freq=np.sqrt(np.linalg.eigvalsh(L.T@((F+F.T)*.5)@L))*CM
    if not np.all(np.isfinite(freq)):raise ValueError('No minimum: check curvature')
    return dict(rA=float(x[0]),angleDeg=float(np.rad2deg(t)),harmonicCm=freq.tolist())


if __name__=='__main__':
    folder=Path(sys.argv[1])
    refined='mp5' in read_surface(folder)[0]
    out=folder.parent/('variational5.json' if refined else 'variational.json')
    data=[]
    configs=[(8,'composite',17,22,()),(8,'composite',21,27,()),
                   (8,'composite',25,32,()),(8,'composite',25,32,(.61,1.50,49.,162.)),
                   (7,'composite',21,27,()),(6,'composite',21,27,()),(8,'cc',21,27,()),(8,'q',21,27,())]
    if refined:
        configs=[(8,'composite',25,32,()),(8,'five',25,32,()),(8,'limit',25,32,()),
                 (8,'limit',30,39,(.60,1.53,48.,164.)),(7,'limit',25,32,()),(6,'limit',25,32,()),
                 (8,'five',30,39,(.60,1.53,48.,164.)),(7,'five',25,32,()),(8,'five',30,39,()),
                 (8,'cc',25,32,()),(8,'q',25,32,())]
    for degree,method,n,na,box in configs:
        fun,rec=fit(folder,degree,method)
        print(degree,method,n,rec['validationRMSECm'],flush=True)
        for iso in 'HD':
            ans=solve(fun,iso,n,na,*([box] if box else []))
            rec[iso]={**ans,**harmonic(fun,iso)}
            print(iso,ans['fundamentalsCm'],ans['seconds'],flush=True)
        rec['shiftCm']=(np.array(rec['D']['fundamentalsCm'])-rec['H']['fundamentalsCm']).tolist()
        data.append(rec)
        out.write_text(json.dumps(data,indent=2,allow_nan=False))
