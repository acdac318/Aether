"""Diagonal dielectric-dependent exchange at X in periodic LiH and LiD.

No empirical gap, permittivity or isotope data are used. This is a perturbative
extension of the quantum PBE model in gap_response.py, not full hybrid SCF.
Atomic units unless specified. Restricted to local Li-q3/H-q1 GTH-PBE and
the cubic rock-salt primitive cell. See methodology in docs/lih-screened.md.
"""
from pathlib import Path
from time import perf_counter
import runpy

import numpy as np
from scipy import fft
from scipy.optimize import brentq

gr = runpy.run_path(str(Path(__file__).with_name('gap_response.py')))
EV = gr['EV']


def _vx(solver, den):
    class PBEExchange:
        def eval_xc(self, xc, *args, **kwargs):
            assert xc == 'PBE,PBE'
            return solver.libxc.eval_xc('GGA_X_PBE', *args, **kwargs)
    return solver.orbitXC.evaluate(PBEExchange(), 'PBE', den, 0.)


def _screen(transitions, delta, volume):
    """Clamped-nuclear independent-particle screening with a rigid scissor."""
    # Spin*electron-hole directions, averaged over Cartesian axes.
    eps = lambda f: 1 + (16*np.pi / (3 * volume))*sum(
        (r2 / (de + f*delta)).sum() for r2, de in transitions)
    a = brentq(lambda f: eps(f)*f - 1, 0., 1., xtol=1e-13)
    return dict(epsilonPBE=float(eps(0)), epsilonUpdated=float(eps(a)), fraction=float(a))


def _star_fields(s,g,q2):
    """Cubic odd vector harmonics in reciprocal space, normalized by 1/|G|."""
    b = 2*np.pi/np.linalg.norm(s.cell.lattice_vectors()[0])/np.sqrt(2.)
    n = np.rint(g/b).astype(int)
    if np.abs(g-b*n).max()>1.e-8:
        raise ValueError('Not a cubic FCC cell')
    g2 = (n*n).sum(axis=1)
    rows = np.flatnonzero((g2>0) & (g2<=q2))
    star = np.sort(abs(n[rows]),axis=1)
    basis = []
    shells = []
    for v in sorted({tuple(t) for t in star}, key=lambda p: (sum(int(i)**2 for i in p),p)):
        for t in sorted(set(v)-{0}):
            use = ((star==v).all(axis=1)[:,None] & (abs(n[rows])==t))
            # Independent coefficients for distinct absolute components of
            # each reciprocal star. Per-axis norm of each field is one.
            field = np.sign(n[rows])*use*np.sqrt(3./use.sum())
            basis.append(field/np.linalg.norm(g[rows],axis=1)[:,None])
            shells.append(int(sum(i*i for i in v)))
    return rows, np.array(basis), shells


def _transition_fields(occ,unocc,rows,vec,shape):
    out = np.empty((len(unocc),len(occ),3,len(vec)),complex)
    for j,vo in enumerate(occ):
        for i in range(0,len(unocc),6):
            q=unocc[i:i+6].conj()*vo
            coeff = fft.fftn(q.reshape(-1,*shape),axes=(1,2,3),
                    norm='forward', overwrite_x=True).reshape(len(q),-1)[:,rows]
            out[i:i+len(q),j] = np.einsum('vr,sra->vas', coeff, vec)
    return out


def _screen_body(transitions,delta,volume,ns):
    # Schur complement of the microscopic static dielectric matrix. Both
    # head and wings are dipoles up to a common phase (the latter up to
    # the field sign), with common 4*pi prefactor from the Coulomb kernel.
    vec=np.concatenate([m[:,:ns+1] for m,de in transitions],axis=0)
    den=np.concatenate([de for m,de in transitions])
    def eps(f):
        h=np.eye(ns+1)+16*np.pi/(3*volume)*(vec.conj().T@(vec/(den[:,None]+f*delta))).real
        return h[0,0]-h[0,1:]@np.linalg.solve(h[1:,1:],h[1:,0])
    a=brentq(lambda f: eps(f)*f-1,0.,1.,xtol=1e-13)
    return dict(epsilonPBE=float(eps(0)), epsilonUpdated=float(eps(a)),fraction=float(a))


def _oscillator_response(transitions,delta,volume):
    """Preserve the PBE finite-space oscillator strengths in a rigid scissor.

    T is the transition moment (including sqrt(weight)), d is in Ha.
    Each rank-one residue d*T*T^dagger remains unchanged, including wings.
    """
    t=np.concatenate([v for v,d in transitions],axis=0)
    e=np.concatenate([d for v,d in transitions])
    p=t*np.sqrt(e)[:,None]
    fsum=(4./3.)*np.sum(abs(p[:,0])**2)
    def eps(alpha):
        y=p/(e[:,None]+alpha*delta)
        a=np.eye(p.shape[1])+16*np.pi/(3*volume)*(y.conj().T@y).real
        return a[0,0]-a[0,1:]@np.linalg.solve(a[1:,1:],a[1:,0])
    alpha=brentq(lambda z: z*eps(z)-1,0.,1.,xtol=1.e-13)
    return dict(effectiveElectronCount=float(fsum), fraction=float(alpha),
                epsilonInitial=float(eps(0.)),epsilonUpdated=float(eps(alpha)))


def calculate(mesh=4, basis='gth-dzvp', fft_grid=48, lattice=4.08,
              memory_mib=3000, max_seconds=1800, *, full_star=False, local_fields=False,
              oscillator=False, isotope=None):
    """Evaluate the direct X gap on a fixed lattice, optionally for one isotope.

    oscillator=True adds the transition-strength approximation alongside
    the standard fixed-dipole model, without another electronic solve.
    """
    if isotope not in (None,'H','D','clamped'):
        raise ValueError('Invalid isotope')
    if any(type(v)!=bool for v in (full_star,local_fields,oscillator)):
        raise TypeError('full_star, local_fields and oscillator must be boolean')
    from pyscf.pbc import tools as pbc_tools
    from pyscf import lib
    begin = perf_counter()
    # This specialist driver has its own mesh policy. Validate the scalar
    # fields using the generic preset and then apply the explicit mesh.
    p = gr['settings'](dict(kind='gapResponse', crystal='LiH', method='PBE',
            basis=basis, pseudo='gth-pbe', fft=fft_grid, isotopes=True,
            lattice=lattice, memoryMB=memory_mib, maxSeconds=max_seconds,
            toleranceHa=1.e-9))
    if type(mesh)!=int or mesh<2 or mesh%2:
        raise ValueError('Use an even k mesh including X')
    # groups() stores integer indices and a dense 3-vector grid before
    # symmetry reduction. Response checks AO storage after reduction.
    if mesh**3>np.iinfo(np.int32).max or 192*mesh**3>memory_mib*2**20:
        raise MemoryError('Insufficient index space or memory for k-point orbits')
    p['mesh']=mesh
    with lib.with_omp_threads(1):
        s = gr['Response'](p)
        if s.cell.nelectron != 4 or any(v[4] != 0 for v in s.cell._pseudo.values()):
            raise ValueError('Requires local Li-q3 and H-q1 pseudopotentials')
        if s.peak + s.ng * (640 + 32*s.nb) > memory_mib*2**20:
            raise MemoryError('Insufficient space for X exchange')
        ref, f0 = s.solve('clamped', s.fixed)
        states = {'clamped': (ref, f0)} if isotope in (None,'clamped') else {}
        for a in ('H','D'):
            if isotope and a!=isotope: continue
            states[a] = s.solve(a, f0)
        # Momentum-space representative of each X valley (units of 2*pi/a).
        # In primitive reciprocal coordinates these are permutations of (0,1/2,1/2).
        star = np.asarray(s.cell.get_abs_kpts(-.5*gr['A']))
        g = s.cell.get_Gv()
        if local_fields:
            rows,vec,shells = _star_fields(s,g,24)
        def orbitals(k, a):
            st, _ = states[a]
            h, u = s.panel(k, s.local+st['pot'])
            e, c = np.linalg.eigh(h)
            return e, c.T@u
        def solve(st, f):
            e, c = np.linalg.eigh(f)
            x = np.flatnonzero(np.linalg.norm(s.k-star[0],axis=1)<1.e-8)
            if len(x) != 1:
                x = np.flatnonzero(np.max(abs(np.sort(s.frac,axis=1)-[-.5,-.5,0]),axis=1)<1.e-8)
            if len(x)!=1:raise ValueError('Missing X representative')
            x=x[0]
            edges = np.arange(s.no-1,s.no+1)
            if max(abs(e[x,edges]-[st['vbm'],st['cb']]))>1e-6:
                raise ValueError('Sampled extrema do not coincide at X')
            vx = _vx(s, st['den'])
            ex = np.array([s.dv*(vx*s.counts)@s.band_density(s.pairs[x],c[x,:,i]) for i in edges])
            eig = []
            for k in star:
                es, psi = orbitals(k, st['iso'])
                if max(abs(es[edges]-e[x,edges]))>1.e-6:
                    raise RuntimeError('X star splitting with cubic potential')
                eig.append(psi[edges])
            return dict(bands=e, co=c, vals=e[x,edges], vx=ex, X=np.array(eig),
                        trans=[], local=[], exchange=np.zeros(2), weights=0., x_error=0.)
        out = {iso: solve(*v) for iso,v in states.items()}
        points = s.cell.make_kpts([mesh]*3)
        mad = float(pbc_tools.madelung(s.cell, points))
        if full_star:
            # Explicit summation over all momenta for validation.
            reps = [(k, 1/len(points), None) for k in points]
        else:
            reps = [(k,w,i) for i,(k,w) in enumerate(zip(s.k,s.w))]
        for k,w,i in reps:
            s.check()
            # Reciprocal Coulomb factors for the orbital product at k-X.
            # The omitted G+k-X=0 head is restored below with the Ewald term.
            xs = star[:1] if full_star else star
            inv = []
            for q in xs:
                qg = g + (k-q)
                norm = np.einsum('ij,ij->i',qg,qg)
                inv.append(4*np.pi/(s.cell.vol*np.where(norm>1e-15,norm,np.inf)))
            if i is not None:
                _, panel = s.panel(k, np.zeros(s.nu))
            for iso, h in out.items():
                if i is None:
                    en, psi = orbitals(k,iso)
                else:
                    en = h['bands'][i]
                    psi = h['co'][i].T@panel
                occ = psi[:s.no]
                unocc = psi[s.no:]
                # Velocity matrix elements from the local Hamiltonian.
                # For off-diagonal elements the constant k term cancels.
                pw = fft.fftn(occ.reshape(-1,*s.shape), axes=(1,2,3),
                              norm='forward').reshape(s.no,-1)
                p2 = np.zeros((s.nb-s.no,s.no))
                vcv = []
                for gv in g.T:
                    grad = fft.ifftn((pw*gv).reshape(-1,*s.shape),axes=(1,2,3),
                                      norm='forward').reshape(s.no,-1)
                    vcv.append((unocc.conj()@grad.T)/s.ng)
                    p2 += abs(vcv[-1])**2
                de = en[s.no:,None]-en[None,:s.no]
                h['trans'].append((w*p2/de**2,de))
                if local_fields or oscillator:
                    r = np.stack(vcv,axis=-1)/de[:,:,None]
                    v = r[...,None]
                    if local_fields:
                        q = _transition_fields(occ,unocc,rows,vec,s.shape)
                        v = np.concatenate((v,q),axis=3)
                    v = v*np.sqrt(w)
                    h['local'].append((v.reshape(-1,v.shape[-1]),np.repeat(de.ravel(),3)))
                for j, vq in enumerate(inv):
                    prod = h['X'][j,:,None,:].conj()*occ[None,:,:]
                    coeff = fft.fftn(prod.reshape(-1,*s.shape),axes=(1,2,3),
                                norm='forward').reshape(2,s.no,-1)
                    h['exchange'] -= (w/len(xs))*np.sum(abs(coeff)**2@vq,axis=1)
                h['weights']+=w
        ans = {}
        for iso,h in out.items():
            assert abs(h['weights']-1)<1.e-10
            h['exchange'][0] -= mad
            sigma = h['exchange']-h['vx']
            delta = sigma[1]-sigma[0]
            if not delta>0:raise ValueError('No positive exchange correction')
            r = _screen(h['trans'],delta,s.cell.vol)
            gap = h['vals'][1]-h['vals'][0]
            r.update(pbeGapEV=float(gap*EV), gapEV=float((gap+r['fraction']*delta)*EV),
               diagonalPBE0EV=float((gap+.25*delta)*EV),
               initialScreenedEV=float((gap+delta/r['epsilonPBE'])*EV),
               fockHa=h['exchange'].tolist(),semilocalXHa=h['vx'].tolist(),
               deltaExchangeEV=float(delta*EV), pbeEdgesHa=h['vals'].tolist(),
               residualHa=states[iso][0]['trace'][-1])
            if local_fields:
                r['localFields'] = {}
                for cutoff in [0,4,8,12,16,24]:
                    nfields = sum(a<=cutoff for a in shells)
                    v = _screen_body(h['local'],delta,s.cell.vol,nfields)
                    v['gapEV'] = float((gap+v['fraction']*delta)*EV)
                    r['localFields'][str(cutoff)] = v
                assert abs(r['localFields']['0']['gapEV']-r['gapEV']) < 1.e-9
                r['lfGapEV'] = r['localFields']['24']['gapEV']
            if oscillator:
                r['oscillator']={}
                for cutoff in ([0,4,8,12,16,24] if local_fields else [0]):
                    nfields=sum(a<=cutoff for a in shells) if local_fields else 0
                    v=_oscillator_response([(t[:,:nfields+1],d) for t,d in h['local']],delta,s.cell.vol)
                    v['gapEV']=float((gap+delta*v['fraction'])*EV)
                    r['oscillator'][str(cutoff)]=v
                r['oscillatorGapEV']=r['oscillator']['0']['gapEV']
                if local_fields:r['oscillatorLocalFieldGapEV']=r['oscillator']['24']['gapEV']
            ans[iso]=r
        keys=['pbeGapEV','diagonalPBE0EV','initialScreenedEV','gapEV']
        if local_fields:keys.append('lfGapEV')
        if oscillator:
            keys.append('oscillatorGapEV')
            if local_fields:keys.append('oscillatorLocalFieldGapEV')
        return dict(format='aether.lih-screened.v1', settings=p, states=ans,
          fullStar=full_star, momentumCount=len(reps), madelungHa=mad,
          differencesMeV={} if isotope else {k:float(1000*(ans['D'][k]-ans['H'][k])) for k in keys},
          elapsedSeconds=perf_counter()-begin, physicalAccuracy='unresolved',
          model='PBE periodic quantum-H mean field + diagonal screened exchange at X, '
                'independent-particle scissor update, fixed nuclei during electronic response'
                + ('; includes finite-space oscillator conservation' if oscillator else ''))

def isotope_pair(lattice_h, lattice_d, **settings):
    """Compare direct X gaps at two structurally distinct lattice constants.

    The D branch at the H structure and the H branch at the D structure
    serve as counterfactuals. Return both decompositions and retain each
    electronic state. Identical lattice constants require only one solve.
    """
    if settings.get('isotope') is not None:
        raise ValueError('isotope_pair requires both isotopes')
    if 'lattice' in settings:
        raise ValueError('Supply the two lattice lengths as lattice_h and lattice_d')
    rh = calculate(lattice=lattice_h, **settings)
    rd = rh if lattice_h == lattice_d else calculate(lattice=lattice_d, **settings)
    components = {}
    for method in rh['differencesMeV']:
        def gap(result, iso):
            return result['states'][iso][method]
        hh, dh = gap(rh,'H'), gap(rh,'D')
        hd, dd = gap(rd,'H'), gap(rd,'D')
        components[method] = dict(
            total=1000*(dd-hh),
            changeMassFirst=dict(mass=1000*(dh-hh), lattice=1000*(dd-dh)),
            changeLatticeFirst=dict(lattice=1000*(hd-hh), mass=1000*(dd-hd)),
            crossTerm=1000*((dd-hd)-(dh-hh)))
    return dict(format='aether.lih-screened-pair.v1', componentsMeV=components,
                atHydrideLength=rh, atDeuterideLength=rd, shared=rh is rd,
                physicalAccuracy='unresolved')
