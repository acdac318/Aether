"""Paired all-electron periodic sfX2C1e and spinor X2C1e calculations."""
from contextlib import redirect_stdout
import json
import math
import os
from pathlib import Path
import runpy
import sys
import time

_BANDS = runpy.run_path(str(Path(__file__).with_name('bands.py')))
check = _BANDS['require']
EV = _BANDS['HA_EV']
DEFAULT = dict(kind='abinitioSOC', basis='sto-3g', xc='lda,vwn', precision=1e-6,
               mesh=[1,1,1], gridLevel=2, toleranceHa=1e-9, maxCycles=60,
               memoryMB=2048, maxSeconds=720, cores=2)


def validate(spec):
    check(type(spec) is dict and spec.get('kind')=='abinitioSOC', 'Use kind=abinitioSOC')
    check(spec.keys() <= set(DEFAULT)|{'atoms','cell'},'Unexpected SOC field. Supply an all-electron input without pseudopotentials.')
    p = {**DEFAULT, **spec}
    check(p['basis'] in ('sto-3g','3-21g','6-31g','6-31g*','cc-pvdz'), 'Unsupported all-electron basis')
    check(p['xc']=='lda,vwn','Only noncollinear LDA/VWN is supported')
    # Share the periodic geometry and mesh checks, without calling the GTH solver.
    _BANDS['validate']({k:p[k] for k in ('atoms','cell','precision','mesh','cores','memoryMB','maxSeconds','maxCycles') if k in p})
    check(len(p['atoms'])<=12 and math.prod(p['mesh'])<=32, 'Up to 12 atoms and 32 k points')
    check(type(p['gridLevel']) is int and 0<=p['gridLevel']<=5, 'Use an integer Becke grid level from 0 to 5')
    check(type(p['toleranceHa']) in (int,float) and 1e-12<=p['toleranceHa']<=1e-6, 'Use a tolerance between 1e-12 and 1e-6 Ha')
    check(2048<=p['memoryMB']<=32768 and p['cores']<=16, 'Allow 2048–32768 MB and at most 16 CPU threads')
    check(1e-9<=p['precision']<=1e-5,'Choose periodic integral precision from 1e-9 to 1e-5')
    return p


def manifold(scalar, spinor, nocc):
    """Diagnostic for an isolated six-state valence manifold, without irrep assignment."""
    if nocc<6:
        return None
    low = spinor[nocc-6:nocc-4]
    high = spinor[nocc-4:nocc]
    delta = (sum(high)/4-sum(low)/2)*1000
    widths = [(max(v)-min(v))*1000 for v in (scalar[nocc-6:nocc], low, high)]
    separated = nocc==6 or all((v[nocc-6]-v[nocc-7])*1000>delta for v in (scalar,spinor))
    accepted = bool(delta>0.01 and separated and max(widths)<min(0.5,delta*.1))
    return dict(scalarSpreadMeV=widths[0], lowerPairSpreadMeV=widths[1],
                upperQuartetSpreadMeV=widths[2], candidateMeV=delta,
                separationMeV=delta if accepted else None, accepted=accepted)


def time_reversal(frac, points, density):
    """Test Bloch-pair spectra and D(k)=iσy D(-k)* (iσy)† in the real AO convention."""
    import numpy as np
    nb=density.shape[-1]//2
    U=np.kron(np.array([[0,1],[-1,0]]),np.eye(nb))
    kerr=pairerr=dmerr=0.
    for i,q in enumerate(frac):
        diff=frac+q
        dist=np.max(abs(diff-np.rint(diff)),axis=1)
        j=int(np.argmin(dist))
        check(dist[j]<1e-7,'The mesh is not closed under k → −k')
        vals=np.asarray(points[i]['energiesEV'])
        pairerr=max(pairerr,1000*float(np.max(abs(vals-points[j]['energiesEV']))))
        if i==j:
            kerr=max(kerr,1000*float(np.max(abs(vals[::2]-vals[1::2]))))
        diff=density[i]-U@density[j].conj()@U.T
        dmerr=max(dmerr,float(np.linalg.norm(diff)/max(1.,np.linalg.norm(density[i]))))
    check(max(pairerr,kerr)<.01 and dmerr<1e-5,
          'Time-reversal symmetry failed. Check SCF convergence, occupations and magnetic order.')
    return dict(kramersErrorMeV=kerr, timeReversalEnergyErrorMeV=pairerr,
                timeReversalDensityError=dmerr)


def _state(mf, label, initial, p, k, frac, deadline):
    import numpy as np
    then = time.perf_counter()
    traces = []
    operators = {}
    def progress(env):
        deadline()
        if not traces:
            operators.update(h=env['h1e'], s=env['s1e'])
        traces.append(dict(iteration=env['cycle']+1,energyHa=float(env['e_tot']),
                           orbitalGradient=float(env['norm_gorb'])))
    mf.chkfile = None
    mf.small_rho_cutoff = 0
    mf.max_cycle = p['maxCycles']
    mf.conv_tol = p['toleranceHa']
    mf.callback = progress
    total = mf.kernel(dm0=initial)
    deadline()
    check(mf.converged and math.isfinite(total) and traces, label+' did not converge')
    h,s = operators['h'],operators['s']
    dm = np.asarray(mf.make_rdm1())
    f = h+mf.get_veff(dm=dm)
    e = np.asarray(mf.mo_energy)
    c = np.asarray(mf.mo_coeff)
    n = mf.cell.nelectron
    ne = np.einsum('kij,kji->',dm,s).real/len(k)
    check(abs(ne-n)<1e-7, 'Electron count mismatch')
    nh = float(max(abs(h-h.conj().transpose(0,2,1)).max(),
                   abs(f-f.conj().transpose(0,2,1)).max()))
    check(nh<1e-7, f'{label} operator is not Hermitian. Tighten precision.')
    residual = float(np.max(abs(f@c-(s@c)*e[:,None,:])))
    check(residual<=max(1e-6,math.sqrt(p['toleranceHa'])*2), f'{label} eigenpair check failed. Tighten SCF and integral tolerances.')
    levels = e*EV
    if label=='scalar':
        levels = np.repeat(levels,2,axis=1)
    check(levels.shape==(len(k),mf.cell.nao_nr()*2) and np.isfinite(levels).all(),'Invalid spinor levels')
    points = [dict(k=q.tolist(), energiesEV=energies.tolist()) for q,energies in zip(frac,levels)]
    edges = _BANDS['explain'](points,n)
    check(not edges['metallic'],f'{label} sampled gap is closed or unresolved. Only insulating occupations are supported.')
    count = (np.array(mf.mo_occ)>0).sum(axis=1)
    check((count==(n//2 if label=='scalar' else n)).all(), 'Inconsistent occupied manifold')
    deadline()
    return dict(energyHa=float(total),electrons=float(ne),points=points,trace=traces,
                nCycles=len(traces),maxNonHermiticityHa=nh,maxEigenResidualHa=residual,
                elapsedSeconds=time.perf_counter()-then, **edges),dm


def _run(p):
    import numpy as np
    from scipy.linalg import block_diag
    import pyscf
    from pyscf.pbc import gto,dft
    from pyscf.pbc.dft import gen_grid
    from pyscf.data.elements import charge
    start = time.perf_counter()
    def deadline():
        if time.perf_counter()-start>p['maxSeconds']:
            raise TimeoutError('Periodic SOC exceeded maxSeconds between SCF iterations')
    atoms = [(q['el'],[q[x] for x in 'xyz']) for q in p['atoms']]
    try:
        z = [charge(sym) for sym,pos in atoms]
    except KeyError as exc:
        raise ValueError('Unknown atomic symbol') from exc
    check(all(1<=n<=36 for n in z) and sum(z)%2==0,'Use an even electron count and elements H–Kr')
    cell = gto.Cell(atom=atoms, a=p['cell'], unit='Angstrom', basis=p['basis'],
                    precision=p['precision'], max_memory=p['memoryMB'], verbose=0)
    cell.build()
    nb = cell.nao_nr()
    n = cell.nelectron
    nk = math.prod(p['mesh'])
    check(0<n<2*nb and nb<=64 and n==sum(z), 'All-electron cell needs virtual levels and at most 64 spatial AOs')
    check(not cell.pseudo and not cell.has_ecp(),'ECPs and pseudopotentials are excluded')
    k = cell.make_kpts(p['mesh'],wrap_around=True)
    frac = cell.get_scaled_kpts(k)
    frac[abs(frac)<1e-10]=0.
    scalar_mf = dft.KRKS(cell,kpts=k,xc=p['xc']).density_fit().sfx2c1e()
    scalar_mf.grids = gen_grid.BeckeGrids(cell)
    scalar_mf.grids.level = p['gridLevel']
    nu = scalar_mf.with_x2c.get_xmol(cell)[0].nao_nr()
    check(nu<=120 and nk*nu**2<=90000 and nk*nb*(1+p['gridLevel'])<=4*p['memoryMB'],
          'The uncontracted X2C cell or sampled AO grid exceeds this worker. Reduce the basis, grid or k mesh.')
    s = np.linalg.eigvalsh(scalar_mf.get_ovlp())
    check(s.min()>1e-7, 'Near-linear dependence in the periodic basis')
    deadline()
    scalar,dm = _state(scalar_mf,'scalar',None,p,k,frac,deadline)
    spinor_mf = dft.KGKS(cell,kpts=k,xc=p['xc']).density_fit().x2c1e()
    spinor_mf.collinear='ncol'
    # Share only geometry-dependent Coulomb integrals and the matched grid.
    # The full complex 2-component electron density is reconverged.
    spinor_mf.with_df=scalar_mf.with_df
    spinor_mf.grids=scalar_mf.grids
    initial=np.asarray([block_diag(.5*d,.5*d) for d in dm],dtype=complex)
    spinor,sdm=_state(spinor_mf,'spinor',initial,p,k,frac,deadline)
    gamma=int(np.argmin(np.linalg.norm(frac,axis=1)))
    a=scalar['points'][gamma]['energiesEV']
    b=spinor['points'][gamma]['energiesEV']
    shell=manifold(a,b,n)
    symmetry=time_reversal(frac,spinor['points'],sdm)
    rows=[]
    for q,r in zip(scalar['points'],spinor['points']):
        x,y=q['energiesEV'],r['energiesEV']
        rows.append([*q['k'],x[n]-x[n-1],y[n]-y[n-1],1000*((y[n]-y[n-1])-(x[n]-x[n-1]))])
    shift=1000*(spinor['gapEV']-scalar['gapEV'])
    warnings=['All-electron one-body X2C1e. No two-electron spin–orbit or picture-change correction. Nonmagnetic insulating target.',
              'Sampled Kohn–Sham gaps. Check k mesh, basis, Becke grid and integral accuracy independently.',
              'Γ levels are matched by energy rank. A 2+4 pattern alone does not establish orbital character or irreducible representations.']
    if min(p['mesh'])==1:
        warnings.append('One or more reciprocal directions have Γ sampling only.')
    if p['basis']=='sto-3g':
        warnings.append('Minimal orbital basis for exercising the solver. Use larger bases to assess physical observables.')
    if shell and not shell['accepted']:
        warnings.append('No resolved isolated 2+4 valence pattern at Γ. A separation is withheld.')
    for key in ('scalar','spinor'):
        state=scalar if key=='scalar' else spinor
        if state['maxEigenResidualHa']>1e-6:
            warnings.append(key+' eigenpair residual exceeds 1e-6 Ha. Tighten SCF before interpreting small splittings.')
    x=list(range(max(0,n-8),min(2*nb,n+8)))
    chart=dict(x=[i-n+1 for i in x], xLabel='Γ · energy rank relative to valence edge',yLabel='Rank shift (meV)',
               series=[dict(label='X2C − sf',values=[1000*(b[i]-a[i]) for i in x])])
    table=dict(columns=['k₁','k₂','k₃','sf gap (eV)','SOC gap (eV)','Δ direct (meV)'],rows=rows)
    summary=f"X2C1e · {spinor['gapEV']:.6g} eV · Δ gap {shift:+.5g} meV"
    if shell and shell['accepted']:
        summary+=f" · Γ 2+4 separation {shell['separationMeV']:.5g} meV"
    return dict(kind='abinitioSOC',format='aether.abinitio-soc.v1',converged=True,
                engine='PySCF '+pyscf.__version__,method='sfX2C1e KRKS / X2C1e noncollinear KGKS · GDF',
                settings=p,spatialAO=nb,x2cAO=nu,beckePoints=len(scalar_mf.grids.weights),edgeIndex=n,
                scalar=scalar,spinor=spinor,scalarGapEV=scalar['gapEV'],socGapEV=spinor['gapEV'],
                gapChangeMeV=shift, gammaValence=shell, **symmetry,
                summary=summary,chart=chart,table=table,warnings=warnings,elapsedSeconds=time.perf_counter()-start)


def calculate(job):
    p=validate(job)
    from pyscf import lib
    with lib.with_omp_threads(p['cores']):
        return _run(p)


if __name__=='__main__':
    try:
        job=validate(json.loads(sys.stdin.buffer.read(131073).decode('utf-8-sig')))
        for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
            os.environ[key]=str(job['cores'])
        with redirect_stdout(sys.stderr):
            result=calculate(job)
        print(json.dumps(result,allow_nan=False,separators=(',',':')))
    except Exception as exc:
        print(str(exc) or type(exc).__name__,file=sys.stderr)
        sys.exit(1)
