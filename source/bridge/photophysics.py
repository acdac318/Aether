"""Independent ΔSCF absorption for a closed-shell PySCF RHF reference.

Real orbitals, fixed-reference IMOM, pairwise symmetric orthogonalization,
spin-free AO transition density and singlet projection after variation.
See docs/photophysics.md for conventions, diagnostics and references.
"""
import math

import numpy as np
from pyscf import scf
from scipy.constants import physical_constants

EV = physical_constants['Hartree energy in eV'][0]


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _minor(bra, ket, metric):
    """Return a spin-sector determinant and its unnormalized transition density.

    Products omitting one singular value stay valid for a rank-deficient
    occupied overlap, including exactly orthogonal single excitations.
    """
    m = bra.T @ metric @ ket
    u, d, vt = np.linalg.svd(m)
    orientation = np.linalg.slogdet(u)[0] * np.linalg.slogdet(vt)[0]
    left = np.cumprod(np.r_[1., d[:-1]])
    right = np.cumprod(np.r_[1., d[:0:-1]])[::-1]
    adj = (vt.T * (orientation * left * right)) @ u.T
    return float(orientation * np.prod(d)), ket @ adj @ bra.T


def transition(bra, ket, metric):
    """Spin-summed <bra|a†_nu a_mu|ket>, AO index order (mu,nu)."""
    a, da = _minor(bra[0], ket[0], metric)
    b, db = _minor(bra[1], ket[1], metric)
    return a*b, b*da + a*db


def _trace(a, b):
    return np.einsum('...ij,ji->...', a, b)


def _singlet(mf, orbitals, metric, *, fixed=None):
    """PAV singlet projector for M_s=0, using one spin rotation integral.

    The matrix elements of scalar operators are polynomials in cos(beta)
    through S_max = N/2. Gauss-Legendre integrates them exactly up to roundoff.
    Spin-off-diagonal exchange terms are needed for the rotated determinant.
    """
    a, b = orbitals
    size, occ = a.shape
    zero = np.zeros_like(a)
    bra = np.block([[a, zero], [zero, b]])
    metric_bra = np.kron(np.eye(2), metric) @ bra
    grid = max(2, (occ+2)//2)
    if fixed is None:
        points, weights = np.polynomial.legendre.leggauss(grid)
        hcore = mf.get_hcore()
    else:
        if grid not in fixed:
            fixed[grid] = np.polynomial.legendre.leggauss(grid)
        points, weights = fixed[grid]
        hcore = fixed['core']
    norm, electronic = 0., 0.
    dm = np.zeros_like(metric)
    for x, w in zip(points, weights):
        c = np.sqrt((1+x)*.5)
        s = np.sqrt((1-x)*.5)
        ket = np.block([[c*a, -s*b], [s*a, c*b]])
        overlap = metric_bra.T @ ket
        weight = .5 * w * np.linalg.det(overlap)
        # All nodes are interior. det >= cos(beta/2)^(2*occ) for a normalized UHF pair.
        _require(weight >= 0, 'Unexpected spin-rotation norm.')
        rho = ket @ np.linalg.solve(overlap, bra.T)
        blocks = rho.reshape(2, size, 2, size).transpose(0, 2, 1, 3).reshape(4, size, size)
        total = blocks[0] + blocks[3]
        j, k = mf.get_jk(mf.mol, blocks, hermi=0)
        exch = np.einsum('xij,xji->', k, blocks[[0, 2, 1, 3]])
        value = _trace(hcore + .5*(j[0]+j[3]), total) - .5*exch
        dm += weight*total
        electronic += weight*value
        norm += weight
    _require(1e-6 < norm <= 1+1e-7, 'Projected singlet norm is too small or invalid.')
    energy = electronic/norm + mf.energy_nuc()
    dm = .5*(dm+dm.T)/norm
    _require(np.isfinite(energy) and abs(_trace(metric, dm)-2*occ) < 1e-6,
             'Projected density failed the electron-count check.')
    return float(norm), float(energy), dm, grid


def _lowdin(g, e, t, overlap):
    """Two-state symmetric orthogonalization, preserving the direction of the transition."""
    _require(abs(overlap) < .95, 'State overlaps too strongly with the reference.')
    a = .5*(1/math.sqrt(1+overlap) + 1/math.sqrt(1-overlap))
    b = .5*(1/math.sqrt(1+overlap) - 1/math.sqrt(1-overlap))
    trans = a*a*t + b*b*t.T + a*b*(g+e)
    delta = (a*a-b*b)*(e-g)
    return trans, delta


def _gmh(exc_ev, delta, mu, warnings):
    # Two-state GMH, project transition dipole along the permanent-dipole difference.
    length = float(np.linalg.norm(delta))
    if length < 1e-6 or np.linalg.norm(mu) < 1e-8:
        warnings.append('No GMH estimate. Dipole difference or transition moment vanishes.')
        return None
    parallel = abs(float(mu @ delta))/length
    if parallel < .1*np.linalg.norm(mu):
        warnings.append('No GMH estimate. The transition moment is nearly perpendicular to the dipole change.')
        return None
    return exc_ev * parallel / math.hypot(length, 2*parallel)


def _moments(energy, e0, overlap, d0, d1, d01, metric, r, warnings):
    _require(energy > e0+1e-6, 'Nonpositive excitation energy or collapse to the reference.')
    t, delta = _lowdin(d0, d1, d01, overlap)
    _require(abs(_trace(metric, t)) < 1e-6 and abs(_trace(metric, delta)) < 1e-6,
             'Density failed the origin-invariance check.')
    mu, change = -_trace(r, t), -_trace(r, delta)
    gap = float(energy-e0)
    _require(np.isfinite(mu).all() and np.isfinite(change).all() and math.isfinite(gap),
             'Non-finite transition properties.')
    if abs(overlap) > .1:
        warnings.append('Significant reference overlap. Treat the diagonal energy gap with caution.')
    out = dict(energyHa=float(energy), excitationEV=gap*EV, overlap=float(overlap),
               oscillatorStrength=float((2/3)*gap*(mu @ mu)),
               transitionDipoleAU=mu.tolist(), deltaDipoleAU=change.tolist(),
               couplingEV=_gmh(gap*EV, change, mu, warnings))
    if len(metric) <= 60:
        out['transitionDensityAO'] = t.tolist()
    return out


def _occupied(coeff, occ):
    return tuple(c[:, mask > .5] for c, mask in zip(coeff, occ))


def _det_overlap(bra, ket, metric):
    return abs(float(np.linalg.det(bra[0].T @ metric @ ket[0]) *
                     np.linalg.det(bra[1].T @ metric @ ket[1])))


def _share_integrals(mf, uhf):
    """Reuse the ordinary RHF Coulomb integrals only within this geometry.

    PySCF builds the same eightfold-packed tensor in every IMOM solve.
    Keep the usual direct-SCF fallback and never seed a different molecule,
    a custom integral representation, or a range-separated calculation.
    """
    mol = uhf.mol
    eri = getattr(mf, '_eri', None)
    if (mf.mol is not mol or type(mf) is not scf.hf.RHF or
            type(uhf) is not scf.uhf.UHF or getattr(mol, 'omega', 0) or
            not isinstance(eri, np.ndarray) or eri.dtype != np.float64 or
            not eri.flags.c_contiguous):
        return
    pairs = mol.nao*(mol.nao+1)//2
    if eri.shape != (pairs*(pairs+1)//2,):
        return
    fits = getattr(uhf, '_is_mem_enough', None)
    if mol.incore_anyway or (fits is not None and fits()):
        uhf._eri = eri


def _solve(mol, mf, hole, particle, cycles, *, fixed=None, jobs=None):
    """Optimize a single alpha promotion relative to the initial RHF orbitals."""
    coeff = np.stack((mf.mo_coeff, mf.mo_coeff))
    occ = np.stack((mf.mo_occ, mf.mo_occ))*.5
    occ[0, hole], occ[0, particle] = 0., 1.
    uhf = scf.UHF(mol)
    uhf.verbose = 0
    uhf.conv_tol = 1e-10
    uhf.conv_tol_grad = 2e-6
    uhf.max_cycle = cycles
    uhf.chkfile = None
    if jobs is not None:
        jobs['_declare_scf_defaults'](uhf,False)
    _share_integrals(mf, uhf)
    scf.addons.mom_occ_(uhf, coeff, occ)
    # PySCF IMOM queries S separately for each spin on every iteration.
    # Restrict reuse to the fresh solver during its fixed-geometry kernel.
    reuse = (fixed is not None and type(uhf) is scf.uhf.UHF
             and not {'get_ovlp', 'get_hcore'}.intersection(vars(uhf)))
    if reuse:
        overlap, core = uhf.get_ovlp, uhf.get_hcore
        geom = mol
        uhf.get_ovlp = lambda mol=None: fixed['metric'] if mol is None or mol is geom else overlap(mol)
        uhf.get_hcore = lambda mol=None: fixed['core'] if mol is None or mol is geom else core(mol)
    try:
        uhf.kernel(dm0=uhf.make_rdm1(coeff, occ))
    finally:
        if reuse:
            del uhf.get_ovlp, uhf.get_hcore
    _require(uhf.converged and math.isfinite(uhf.e_tot), 'IMOM-UHF did not converge.')
    _require(all(np.count_nonzero(o > .5) == mol.nelectron//2 for o in uhf.mo_occ),
             'Unexpected excited-state occupation.')
    return uhf, _occupied(coeff, occ)


def calculate(mol, mf, spec, *, jobs=None):
    """Calculate vertical absorption from one occupied orbital to successive virtuals.

    occupied = 0 selects HOMO, virtual = 0 selects LUMO. Output orbital
    indices occupied and virtual are absolute, zero-based spatial MO indices.
    """
    _require(isinstance(spec, dict), 'Expected ΔSCF options.')
    _require(mf.mol is mol and mf.converged and mol.spin == 0 and mol.nelectron > 0
             and type(mf) is scf.hf.RHF and not mol.symmetry and mol.nao <= 80
             and np.isrealobj(mf.mo_coeff) and np.isfinite(mf.mo_coeff).all()
             and np.isfinite(mf.e_tot), 'Use a converged, real, plain closed-shell RHF reference with up to 80 AOs.')
    no = mol.nelectron//2
    coeff = np.asarray(mf.mo_coeff)
    nv = coeff.shape[1]-no
    _require(np.all(mf.mo_occ[:no] == 2) and np.all(mf.mo_occ[no:] == 0)
             and np.all(np.diff(mf.mo_energy) >= -1e-7), 'Use canonical RHF orbitals in energy order.')
    h, p, roots, cycles = (spec.get(k, v) for k, v in (
        ('occupied', 0), ('virtual', 0), ('roots', 1), ('maxCycle', 80)))
    _require(all(type(x) is int for x in (h, p, roots, cycles)) and 1 <= roots <= 12
             and 5 <= cycles <= 200 and 0 <= h < no and p >= 0,
             'Check occupied/virtual offsets, requested roots (1–12) and maxCycle (5–200).')
    _require(p+roots <= nv, f'Only {nv} virtual orbitals. Reduce the virtual offset or root count.')
    metric = mf.get_ovlp()
    _require(np.max(np.abs(coeff.T @ metric @ coeff-np.eye(no+nv))) < 1e-7,
             'The reference orbitals are not orthonormal in the AO metric.')
    fixed = None
    if (not {'get_ovlp', 'get_hcore'}.intersection(vars(mf))
            and scf.hf.RHF.get_ovlp is scf.uhf.UHF.get_ovlp
            and scf.hf.RHF.get_hcore is scf.uhf.UHF.get_hcore):
        fixed = dict(metric=metric, core=mf.get_hcore())
    d0 = mf.make_rdm1()
    ground = (coeff[:, :no],)*2
    e0 = float(mf.e_tot)
    with mol.with_common_orig((0., 0., 0.)):
        r = mol.intor_symmetric('int1e_r', comp=3)
    states, accepted = [], []
    caveats = [
        'IMOM follows a chosen orbital promotion. Targets are not sorted or guaranteed excited eigenstates.',
        'Unprojected M_s=0 UHF strengths mix spin states. See singlet for projection after variation.',
        'Löwdin orthogonalization is pairwise. GMH assumes two charge-transfer states and supplies no rate.'
    ]
    for root in range(roots):
        hole, particle = no-1-h, no+p+root
        warnings = []
        row = dict(occupied=hole, virtual=particle, occupiedOffset=h, virtualOffset=p+root,
                   converged=False, scfConverged=False, energyHa=None, excitationEV=None, overlap=None,
                   oscillatorStrength=None, transitionDipoleAU=None, deltaDipoleAU=None,
                   couplingEV=None, s2=None, singlet=None, warnings=warnings)
        states.append(row)
        for i in (hole, particle):
            if np.count_nonzero(np.abs(mf.mo_energy-mf.mo_energy[i]) < 1e-5) > 1:
                warnings.append('Degenerate target orbitals. Results can depend on their orientation.')
                break
        try:
            excited, initial = _solve(mol, mf, hole, particle, cycles, fixed=fixed, jobs=jobs)
            ket = _occupied(excited.mo_coeff, excited.mo_occ)
            s2 = float(excited.spin_square(s=metric if fixed is not None else None)[0])
            projection = coeff.T @ metric @ ket[0]
            loss = 1.-float(projection[hole] @ projection[hole])
            gain = float(projection[particle] @ projection[particle])
            target = _det_overlap(initial, ket, metric)
            overlap, t = transition(ground, ket, metric)
            row.update(scfConverged=True, s2=s2, overlap=overlap,
                       targetOverlap=target, holeLoss=loss, particleGain=gain,
                       cycles=int(getattr(excited, 'cycles', 0)))
            _require(math.isfinite(s2) and min(loss, gain) >= .2 and target >= .05,
                     'Promotion lost during optimization. Discarded as a possible state collapse.')
            _require(all(_det_overlap(previous, ket, metric) < .995 for previous in accepted),
                     'Converged to a duplicate determinant. Discarded.')
            if min(loss, gain) < .6 or target < .3:
                warnings.append('Weak target retention. Check orbital character before assigning the line.')
            if abs(s2-1) > .2:
                warnings.append('Spin expectation differs substantially from a singly excited mixed determinant.')
            d1 = ket[0] @ ket[0].T + ket[1] @ ket[1].T
            row.update(_moments(excited.e_tot, e0, overlap, d0, d1, t, metric, r, warnings))
            row['converged'] = True
            accepted.append(ket)
            try:
                weight, energy, dm, grid = _singlet(mf, ket, metric, fixed=fixed)
                issues = []
                singlet = _moments(energy, e0, overlap/math.sqrt(weight), d0, dm, t/math.sqrt(weight),
                                   metric, r, issues)
                row['singlet'] = dict(singlet, weight=weight, quadraturePoints=grid, warnings=issues)
            except (np.linalg.LinAlgError, FloatingPointError, ValueError, RuntimeError) as err:
                warnings.append('Singlet projection failed. '+str(err))
        except (np.linalg.LinAlgError, FloatingPointError, ValueError, RuntimeError) as err:
            warnings.append(str(err))
    if not accepted:
        caveats.append('No accepted states. Review target offsets, basis and convergence diagnostics.')
    if mol.nao > 60:
        caveats.append('Transition density omitted above 60 AOs.')
    return dict(method='ΔSCF · RHF → IMOM-UHF / PAV singlet', energyHa=e0, states=states,
                aoLabels=mol.ao_labels(), warnings=caveats)
