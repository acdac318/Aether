"""Optical Q=0 singlets in the static Tamm–Dancoff approximation."""
from contextlib import redirect_stdout
import json
import math
import os
from pathlib import Path
import runpy
import sys
import time

EV = 27.211386245981
BOHR_A = 0.529177210903
HBARC_EV_CM = 1.973269804593025e-5
DEFAULT = dict(polarization=[0,0,1], widthEV=.15, energyRangeEV=[0,35],
               samples=351, includeKernel=False)
BAND_KEYS = {'bands','quasiparticles','nw','scissorEV','occupiedWindow','emptyWindow'}
MAX_TRANSITIONS = 1024


def check(ok, message):
    if not ok:
        raise ValueError(message)


def finite(v):
    return type(v) in (float,int) and math.isfinite(v)


def hermitian(h, name):
    import numpy as np
    err = np.max(abs(h-h.conj().T))
    check(np.isfinite(h).all() and err<=1e-7,
          f'{name} must be Hermitian (error {err:.3g} eV). Check phases or tighten bands.precision to 1e-7 or smaller.')
    return (h+h.conj().T)/2


def restore(source):
    """Read orthonormal transition kernels, with k weights already in the matrices."""
    import numpy as np
    keys = {'gapsEV','directEV','directImagEV','exchangeEV','exchangeImagEV','dipolesBohr',
            'dipolesImagBohr','nKPoints','volumeA3','labels'}
    check(type(source) is dict and source.keys()<=keys,'Unexpected optical kernel key')
    required = {'gapsEV','directEV','exchangeEV','dipolesBohr','nKPoints','volumeA3'}
    check(required<=source.keys(), 'Incomplete optical kernel')
    check(isinstance(source['gapsEV'],list),'Expected gapsEV array')
    n = len(source['gapsEV'])
    nk = source['nKPoints']
    volume = source['volumeA3']
    check(type(nk) is int and 1<=nk<=n<=MAX_TRANSITIONS and n%nk==0,
          'Use equal numbers of transitions per k point and up to 1024 transitions')
    check(finite(volume) and .1<=volume<1e8,'Check volumeA3')
    labels = source.get('labels',[str(i+1) for i in range(n)])
    check(type(labels) is list and len(labels)==n and
          all(type(x) is str and 0<len(x)<=96 for x in labels) and len(set(labels))==n,
          'Use distinct short labels for each transition')

    def matrix(key, shape):
        a = np.asarray(source[key])
        check(a.shape==shape and a.dtype.kind in 'iuf' and np.isfinite(a).all() and np.max(abs(a))<=1e6,
              'Invalid shape or value for '+key)
        return a.astype(float)

    def combine(real, imag, shape):
        z = matrix(real,shape)
        if imag in source:
            z = z + 1j*matrix(imag,shape)
        return z

    gaps = matrix('gapsEV',(n,))
    check(gaps.min()>0,'Transitions must have positive gaps')
    dipoles = combine('dipolesBohr','dipolesImagBohr',(n,3))
    direct = combine('directEV','directImagEV',(n,n))
    exchange = combine('exchangeEV','exchangeImagEV',(n,n))
    return gaps,direct,exchange,dipoles,labels,nk,volume


def susceptibility(energies, weights, volume, grid, width):
    """Longitudinal response of independent poles with the negative-energy mirror."""
    import numpy as np
    # Atomic units. Oscillator strengths include the closed-shell factor of two.
    omega2 = ((grid+1j*width)/EV)**2
    eps = np.ones_like(omega2)
    prefactor = 4*np.pi*BOHR_A**3/volume
    for start in range(0,len(energies),128):
        span = slice(start,start+128)
        poles = (energies[span,None]/EV)**2
        # Frequencies are independent. Retain the original transition blocks
        # and summation order. A singleton tail would turn the strided sum
        # into NumPy's contiguous (pairwise) reduction, so absorb it here.
        width_points = len(grid) if len(grid)*len(poles) <= 32768 else 128
        first = 0
        while first < len(grid):
            end = min(first+width_points,len(grid))
            if len(grid)-end == 1:
                end += 1
            denom = poles-omega2[first:end]
            np.divide(weights[span,None],denom,out=denom)
            eps[first:end] += prefactor*np.sum(denom,axis=0)
            del denom
            first = end
    check(np.isfinite(eps).all() and np.min(eps.imag)>=-1e-11,'Non-passive or invalid dielectric response')
    alpha = 2*grid*np.sqrt(eps).imag/HBARC_EV_CM
    return eps,alpha


def _prepare(data):
    import numpy as np
    gaps,direct,exchange,dipoles,labels,nk,volume = data
    direct = hermitian(direct,'Screened direct kernel')
    exchange = hermitian(exchange,'Exchange kernel')
    h = np.diag(gaps)-direct+2*exchange
    energies,vec = np.linalg.eigh(h)
    check(np.isfinite(energies).all() and energies[0]>0,
          'Nonpositive singlet excitation. Check the insulating reference and the kernel.')
    residual = float(np.max(np.linalg.norm(h@vec-vec*energies,axis=0)))
    check(residual<1e-7,'Large optical eigenpair residual')
    # dipoles are <v|r|c>. Columns of vec contain ket coefficients.
    d = math.sqrt(2/nk)*dipoles
    interacting = vec.T@d
    check(abs(np.linalg.norm(d)-np.linalg.norm(interacting))<1e-8*max(1.,np.linalg.norm(d)),
          'Transition-projection norm changed')

    leading = []
    for i, e in enumerate(energies):
        j = int(np.argmax(abs(vec[:,i])))
        leading.append((float(e), j, float(abs(vec[j,i])**2)))
    matrices = gaps,direct,exchange,dipoles,tuple(labels),nk,volume
    return matrices,energies,leading,d,interacting,residual


def optical(data, p):
    check(not p['includeKernel'] or len(data[0])<=48,'Set includeKernel=false for more than 48 transitions')
    return _response(_prepare(data),p)


def _response(prepared, p):
    import numpy as np
    matrices,energies,leading,d,interacting,residual = prepared
    gaps,direct,exchange,dipoles,labels,nk,volume = matrices
    n = len(gaps)
    check(not p['includeKernel'] or n<=48,'Set includeKernel=false for more than 48 transitions')
    pol = np.asarray(p['polarization'],float)
    pol /= np.linalg.norm(pol)
    f = (2/EV)*energies*abs(interacting@pol)**2
    f0 = (2/EV)*gaps*abs(d@pol)**2
    grid = np.linspace(*p['energyRangeEV'],p['samples'])
    eps,alpha = susceptibility(energies,f,volume,grid,p['widthEV'])
    eps0,alpha0 = susceptibility(gaps,f0,volume,grid,p['widthEV'])
    bright = np.flatnonzero(f>1e-8)
    states = []
    for i,(e,j,weight) in enumerate(leading):
        states.append(dict(root=i+1,energyEV=e,oscillatorStrength=float(f[i]),
                       leadingIndex=j+1,leadingLabel=labels[j],leadingWeight=weight))
    spectrum = dict(energyEV=grid.tolist(),epsilon1=eps.real.tolist(),epsilon2=eps.imag.tolist(),
                    absorptionCm=alpha.tolist(),independentAbsorptionCm=alpha0.tolist(),
                    independentEpsilon1=eps0.real.tolist(),independentEpsilon2=eps0.imag.tolist())
    out = dict(nTransitions=n,nKPoints=nk,volumeA3=volume,polarization=pol.tolist(),
               minTransitionEV=float(gaps.min()),lowestExcitonEV=float(energies[0]),
               brightExcitonEV=float(energies[bright[0]]) if bright.size else None,
               redshiftEV=float(gaps.min()-energies[0]),maxResidualEV=residual,
               states=states,spectrum=spectrum)
    if p['includeKernel']:
        out['kernel'] = dict(gapsEV=gaps.tolist(),labels=list(labels),volumeA3=volume,nKPoints=nk,
            directEV=direct.real.tolist(),directImagEV=direct.imag.tolist(),
            exchangeEV=exchange.real.tolist(),exchangeImagEV=exchange.imag.tolist(),
            dipolesBohr=dipoles.real.tolist(),dipolesImagBohr=dipoles.imag.tolist())
    return out


def _pairs(mesh, scaled):
    """For each transfer q return all links k -> k+q, modulo a reciprocal vector."""
    import numpy as np
    m = np.asarray(mesh)
    coords = np.rint(scaled*m).astype(int)
    index = {tuple(c%m):i for i,c in enumerate(coords)}
    check(len(index)==math.prod(mesh)==len(coords) and np.max(abs(coords-scaled*m))<1e-7,
          'Use a complete Gamma-centred uniform mesh')
    for q in coords:
        yield np.array([index[tuple((k+q)%m)] for k in coords])


def _factors(mf, i, j):
    import numpy as np
    n = mf.cell.nao_nr()
    left,right = mf.mo_coeff[i],mf.mo_coeff[j]
    blocks = []
    for a,b,sign in mf.with_df.sr_loop(mf.kpts[[i,j]],compact=False,max_memory=mf.max_memory*.1):
        check(sign==1,'Positive-metric 3D Coulomb factors required')
        z = a if b is None else a+1j*b
        blocks.append(left.conj().T@z.reshape(-1,n,n)@right)
    return np.concatenate(blocks)


def _screen(blocks, ks, links, m):
    """Auxiliary-space static RPA, retaining both occupied-empty orientations."""
    import numpy as np
    nk = len(ks)
    dim = blocks[0].shape[0]
    eps = np.eye(dim,dtype=complex)
    for i,j in enumerate(links):
        L = blocks[i]
        check(L.shape[0]==dim, 'Incompatible auxiliary ranks in a transfer block')
        de = ks[j,None,m:]-ks[i,:m,None]
        de_rev = ks[i,m:,None]-ks[j,None,:m]
        for x,e in ((L[:,:m,m:],de),(L[:,m:,:m],de_rev)):
            a = (x/np.sqrt(e)).reshape(dim,-1)
            eps += (2/nk)*(a@a.conj().T)
    return eps


def _kernel(mf, mesh, ks, m, nv, nc, deadline):
    """Static singlet kernels in the |c k><v k| basis, one transfer at a time."""
    import numpy as np
    nk = len(ks)
    nt = nv*nc
    scaled = mf.cell.get_scaled_kpts(mf.kpts)
    v,c = slice(m-nv,m),slice(m,m+nc)
    direct = np.empty((nk,nt,nk,nt),complex)
    exchange = None
    for links in _pairs(mesh,scaled):
        deadline()
        blocks = [_factors(mf,i,j) for i,j in enumerate(links)]
        eps = _screen(blocks,ks,links,m)
        aux = len(eps)
        if np.array_equal(links,np.arange(nk)):
            trans = np.hstack([L[:,v,c].reshape(aux,-1) for L in blocks])
            exchange = trans.conj().T@trans
        ab = np.hstack([L[:,c,c].reshape(aux,-1) for L in blocks])
        w = np.linalg.solve(eps,ab)
        check(np.linalg.norm(eps@w-ab)<1e-8*max(1.,np.linalg.norm(ab)),'Static RPA inversion failed')
        for i,j in enumerate(links):
            t = blocks[i][:,v,v].reshape(aux,-1).conj().T@w[:,i*nc*nc:(i+1)*nc*nc]
            direct[i,:,j,:] = t.reshape(nv,nv,nc,nc).transpose(0,2,1,3).reshape(nt,nt)
    check(exchange is not None,'Missing q=0 sector')
    return direct.reshape(nk*nt,nk*nt)*(EV/nk),exchange*(EV/nk)


def _dipoles(mf, ks, m, nv, nc):
    import numpy as np
    from pyscf.pbc.gto.pseudo.pp_int import fake_cell_vnl
    cell,kpts = mf.cell,mf.kpts
    # Local potential contribution to i times minus the velocity operator.
    grad = np.asarray(cell.pbc_intor('int1e_ipovlp', comp=3, hermi=0, kpts=kpts),complex)
    _,nonlocal_blocks = fake_cell_vnl(cell)
    if len(nonlocal_blocks):
        from pyscf.pbc.gto.pseudo.ppnl_velgauge import get_gth_pp_nl_velgauge_commutator
        grad -= get_gth_pp_nl_velgauge_commutator(cell,np.zeros(3),kpts=kpts)
    check(np.max(abs(grad+grad.conj().swapaxes(-2,-1)))<1e-5,'Non-Hermitian velocity operator')
    out = []
    for i,C in enumerate(mf.mo_coeff):
        v,c = slice(m-nv,m),slice(m,m+nc)
        de = ks[i,None,c]-ks[i,v,None]
        r = -(C[:,v].conj().T@grad[i]@C[:,c])/de
        out.append(r.reshape(3,-1).T)
    return np.vstack(out)

def periodic(job, settings, warnings, started):
    """Gaussian-DF periodic restricted reference and optional one-shot GW."""
    bands = runpy.run_path(str(Path(__file__).with_name('bands.py')))
    raw = job['bands']
    p = bands['validate'](raw)
    check(not p['path'] and not raw.get('pdos') and 'pathSteps' not in raw and 'integration' not in raw,
          'Use mesh-only bands without integration, pdos or pathSteps. Optics uses Gaussian density fitting.')
    check(p['xc'] in ('lda,vwn','pbe') and len(p['atoms'])<=12,
          'Use LDA or PBE, up to 12 atoms')
    mode = job.get('quasiparticles','ks')
    check(mode in ('gw','ks'),'Choose gw or ks')
    nk = math.prod(p['mesh'])
    if mode=='gw':
        check(nk<=8 and 'scissorEV' not in job,'Use up to eight k points for G0W0 without scissorEV')
        nw = job.get('nw',64)
        check(type(nw) is int and 16<=nw<=256,'Use 16–256 frequency points')
        settings['nw'] = nw
    else:
        check('nw' not in job, 'nw is only meaningful with gw')
        scissor = job.get('scissorEV',0)
        check(finite(scissor) and abs(scissor)<=100,'Check scissorEV')
        settings['scissorEV'] = scissor
        warnings.append('KS diagonal with the stated rigid shift. No GW corrections were evaluated.')
    settings.update(bands={k:x for k,x in p.items() if k not in ('pathSteps','integration')},
                    quasiparticles=mode)
    settings['bands']['pdos'] = False
    import numpy as np
    import pyscf
    from pyscf import lib
    from pyscf.pbc import gto,dft

    def deadline(*_):
        if time.perf_counter()-started>p['maxSeconds']:
            raise TimeoutError('Optical request exceeded maxSeconds between stages')

    with lib.with_omp_threads(p['cores']):
        atoms = [(a['el'],[a[k] for k in 'xyz']) for a in p['atoms']]
        cell = gto.Cell(atom=atoms,a=p['cell'],unit='Angstrom',precision=p['precision'],
                        basis=p['basis'],pseudo=p['pseudo'],max_memory=p['memoryMB'],verbose=0)
        cell.build()
        n = cell.nao_nr()
        m = cell.nelectron//2
        check(cell.nelectron==2*m and 0<m<n<=32,'Require even occupied electrons, virtual bands and ≤32 AOs')
        nv,nc = job.get('occupiedWindow',m),job.get('emptyWindow',n-m)
        check(type(nv) is int and type(nc) is int and 1<=nv<=m and 1<=nc<=n-m,
              'Check occupiedWindow and emptyWindow against the basis')
        settings.update(occupiedWindow=nv,emptyWindow=nc)
        nt = nv*nc*nk
        check(nt<=MAX_TRANSITIONS and (not settings['includeKernel'] or nt<=48),
              'Reduce active windows, k mesh or disable includeKernel. At most 1024 transitions, 48 for export.')
        budget = p['memoryMB']*1024**2
        check(math.prod(cell.mesh)*n*16<budget*.5,'Grid exceeds memory estimate')
        kpts = cell.make_kpts(p['mesh'],wrap_around=True)
        mf = dft.KRKS(cell,kpts=kpts,xc=p['xc']).density_fit()
        mf.conv_tol = min(1e-9,p['precision']/10)
        mf.max_cycle = p['maxCycles']
        mf.chkfile = None
        mf.callback = deadline
        from pyscf.pbc.df.df import make_modrho_basis
        aux = int(make_modrho_basis(cell,mf.with_df.auxbasis).nao_nr())
        estimate = 16*(10*aux**2+8*nk*aux*n**2+12*nt**2)
        if mode=='gw':
            estimate += 16*nk**2*n**2*nw
        check(estimate<.7*budget,'Estimated dielectric or transition arrays exceed memory allowance')
        check(16*aux*n*n*nk*nk<2**31,'Estimated Gaussian-DF scratch exceeds 2 GiB')
        mf.with_df.build(j_only=False)
        deadline()
        total = float(mf.kernel())
        check(mf.converged and math.isfinite(total),'Periodic DFT SCF failed')
        deadline()
        ks,occ = np.asarray(mf.mo_energy),np.asarray(mf.mo_occ)
        def gap(e):
            return float((e[:,m:].min()-e[:,:m].max())*EV)
        check(ks.shape==(nk,n) and np.all(occ[:,:m]==2) and np.all(occ[:,m:]==0) and gap(ks)>.001,
              'Require the same insulating occupation at every sampled k point')
        if mode=='gw':
            from pyscf.pbc import gw
            solver = gw.KRGW(mf,freq_int='cd')
            solver.fc = False
            solver.linearized = False
            qp = np.asarray(solver.kernel(nw=nw))
            check(solver.converged and qp.shape==(nk,n) and np.isfinite(qp).all(),'GW pole solver did not converge')
            deadline()
        else:
            qp = ks.copy()
            qp[:,m:] += scissor/EV
        check(gap(qp)>0,'Corrected bands overlap at reference filling')
        if (p['xc']=='lda,vwn')!=(p['pseudo']=='gth-pade'):
            warnings.append('The XC and pseudopotential references differ.')
        if nv<m or nc<n-m:
            warnings.append('Windowed transitions. Check degeneracies and converge the retained bands.')
        warnings.append('No long-wavelength head/wing or finite-size correction. Refine the cell, k mesh, frequency integration and basis sets.')
        warnings.append('Dipoles use KS velocities including GTH nonlocal terms, divided by KS gaps. QP and excitonic corrections retain these dipoles.')
        gaps = (qp[:,None,m:m+nc]-qp[:,m-nv:m,None]).ravel()*EV
        labels = [f'k{i+1} {v+1}->{a+1}' for i in range(nk) for v in range(m-nv,m) for a in range(m,m+nc)]
        dipoles = _dipoles(mf,ks,m,nv,nc)
        direct,exchange = _kernel(mf,p['mesh'],ks,m,nv,nc,deadline)
        deadline()
        data = (gaps,direct,exchange,dipoles,labels,nk,float(abs(np.linalg.det(p['cell']))))
        result = optical(data,settings)
        deadline()
        result.update(engine='PySCF '+pyscf.__version__,ksGapEV=gap(ks),diagonalGapEV=gap(qp),
                      ksEnergyHa=total,kPoints=cell.get_scaled_kpts(kpts).tolist(),
                      method=('G0W0' if mode=='gw' else 'KS')+' / static-RPA singlet BSE-TDA / GDF')
        return result


def calculate(job):
    return _calculate(job)


def sweep(kernel, conditions):
    """Stream standard opticalBulk reports at multiple polarizations and widths."""
    # One private snapshot per sweep, with no global cache or cross-job
    # reuse. Include diagonalization time in the first report only.
    cache = {}
    for options in conditions:
        check(type(options) is dict and options.keys()<=DEFAULT.keys(), 'Expected optical controls')
        yield _calculate(dict(kind='opticalBulk',kernel=kernel,**options),cache)


def _calculate(job, cache=None):
    started = time.perf_counter()
    check(type(job) is dict and job.get('kind')=='opticalBulk','Expected kind=opticalBulk')
    allowed = {'kernel'} if 'kernel' in job else BAND_KEYS
    check(job.keys()<=allowed|DEFAULT.keys()|{'kind'} and ('kernel' in job or 'bands' in job),
          'Use a kernel or a mesh-only bands input. Remove unsupported settings.')
    settings = {k:job.get(k,v) for k,v in DEFAULT.items()}
    if cache is not None:
        # Avoid aliasing between reports, the caller's controls and defaults.
        for key in ('polarization','energyRangeEV'):
            if type(settings[key]) is list:
                settings[key] = settings[key].copy()
    settings['kind'] = 'opticalBulk'
    pol,width,limits = settings['polarization'],settings['widthEV'],settings['energyRangeEV']
    check(type(pol) is list and len(pol)==3 and all(finite(a) and abs(a)<1e6 for a in pol)
          and math.hypot(*pol)>1e-10,'Specify a finite nonzero Cartesian polarization')
    check(type(limits) is list and len(limits)==2 and all(finite(x) for x in limits)
          and 0<=limits[0]<limits[1]<=5000,'Check energyRangeEV')
    check(finite(width) and .0001<=width<=20,'Check widthEV (Lorentzian half width)')
    check(type(settings['samples']) is int and 2<=settings['samples']<=2048 and
          type(settings['includeKernel']) is bool,'Use 2–2048 samples and a boolean includeKernel')
    warnings = ['Vertical spin singlets in the static Tamm–Dancoff approximation. No phonons, spin–orbit coupling, free-carrier response or dynamical screening.',
                'Polarization-projected dielectric response. Absorption assumes a scalar optical channel. Redshift uses the minimum included direct transition.']
    if (limits[1]-limits[0])/(settings['samples']-1)>width:
        warnings.append('Spectral step exceeds half width. Refine the energy axis.')
    if 'kernel' in job:
        if cache is None:
            result = optical(restore(job['kernel']),settings)
        else:
            if 'poles' not in cache:
                cache['poles'] = _prepare(restore(job['kernel']))
            result = _response(cache['poles'],settings)
        result.update(method='Supplied singlet BSE-TDA kernel',engine='NumPy')
        warnings.append('Save the supplied kernel with the settings to preserve all input data.')
    else:
        result = periodic(job,settings,warnings,started)
    if result['brightExcitonEV'] is None:
        warnings.append('All projected oscillator strengths are below threshold.')
    elif not limits[0]<=result['brightExcitonEV']<=limits[1]:
        warnings.append('First bright state is outside the chosen energy range.')
    result.update(kind='opticalBulk',format='aether.optical-bulk.v1',converged=True,
                  settings=settings,warnings=warnings,elapsedSeconds=time.perf_counter()-started)
    return result


if __name__=='__main__':
    try:
        data = sys.stdin.buffer.read(33554433)
        check(len(data)<=33554432,'Optical input is limited to 32 MiB')
        job = json.loads(data.decode('utf-8-sig'))
        cores = job.get('bands',{}).get('cores',1)
        check(type(cores) is int and 1<=cores<=64,'Check cores')
        for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
            os.environ[key] = str(cores)
        with redirect_stdout(sys.stderr):
            out = calculate(job)
        print(json.dumps(out,allow_nan=False,separators=(',',':')))
    except Exception as exc:
        print(json.dumps({'error':str(exc) or type(exc).__name__}))
        sys.exit(1)
