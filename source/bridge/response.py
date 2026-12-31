"""Aether. Closed-shell RHF response on an explicitly supplied molecular geometry.
Usage: python -I -B response.py input.json > result.json
Inputs: aether.response.v1 or aether.response.series.v1 (template and variants).
Needs PySCF, SciPy and NumPy. No solver files or code are accepted from JSON.
"""
from functools import lru_cache
import json
import math
import os
import sys

ELEMENTS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()
BASES = ("sto-3g","6-31g","6-31g*","6-31g**","6-31++g**","cc-pvdz","aug-cc-pvdz","def2-svp","def2-svpd")
DEFAULTS = dict(charge=0,multiplicity=1,basis="6-31g**",field=.001,laserNM=532.,temperature=298.15,
                wavelengthsNM=[532.],raman=True,displacement=.005,masses=[],width=15.,cores=1,memoryMB=1024)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def validate(obj):
    require(isinstance(obj,dict) and not set(obj)-set(DEFAULTS)-{"atoms","format"} and
            obj.get("format","aether.response.v1")=="aether.response.v1", "Unsupported response input")
    s = {**DEFAULTS,**obj}
    require(s["basis"] in BASES and type(s["multiplicity"]) is int and s["multiplicity"]==1 and
            type(s["raman"]) is bool, "Closed-shell RHF only")
    def num(v,lo,hi):
        return type(v) in (int,float) and lo<=v<=hi
    for k,lo,hi in (("field",.0001,.003),("laserNM",200,2500),("temperature",1,3000),
                    ("displacement",.001,.03),("width",1,100),("charge",-32,32),("cores",1,32),("memoryMB",512,65536)):
        require(num(s[k],lo,hi) and (type(DEFAULTS[k]) is float or type(s[k]) is int), "Invalid "+k)
    atoms=s["atoms"]
    require(isinstance(atoms,list) and 1<=len(atoms)<=32 and (len(atoms)>1 or not s["raman"]),
            "Use 1–32 atoms, at least two for Raman")
    require(isinstance(s["wavelengthsNM"],list) and len(s["wavelengthsNM"])<=30 and
            all(num(x,100,10000) for x in s["wavelengthsNM"]), "Specify up to 30 wavelengths in nm")
    require(isinstance(s["masses"],list) and (not s["masses"] or s["raman"] and len(s["masses"])==len(atoms)
            and all(num(x,0,350) and (not x or x>=.5) for x in s["masses"])), "Invalid isotope masses")
    points=[]
    ne=-s["charge"]
    for a in atoms:
        require(isinstance(a,dict) and set(a)=={"el","x","y","z"} and a["el"] in ELEMENTS, "Invalid atom")
        pt=tuple(a[k] for k in "xyz")
        require(all(num(x,-10000,10000) for x in pt) and all(math.dist(pt,p)>=.2 for p in points),"Invalid coordinates")
        ne+=ELEMENTS.index(a["el"])+1
        points.append(pt)
    require(ne>=2 and ne%2==0, "Need a positive even electron count")
    return s


def _positive_with_margin(matrix, threshold, scale):
    """Certify a positive lower triangle well clear of the eigensolver threshold."""
    import numpy as np
    if not np.isfinite(scale) or not np.isfinite(matrix).all():
        return False
    shifted = matrix.copy()
    # Cover rounding of the shift, factorization, and interpolated matrices.
    # A marginal factorization always takes the original eigenvalue path.
    shifted.flat[::len(matrix)+1] -= threshold + 128*np.finfo(float).eps*len(matrix)*max(1.,scale)
    try:
        return bool(np.isfinite(np.linalg.cholesky(shifted)).all())
    except np.linalg.LinAlgError:
        return False


def _response_modes(plus, inverse, d, omega_max):
    """Factor the full response pencil once for a long sub-resonant sweep.

    V.T @ plus @ V = I and V.T @ inverse @ V = diag(mu).
    No modes are dropped. Check each solution in the original occupied-virtual
    equations, including entries in the upper triangles unused by eigh.
    """
    import numpy as np
    from scipy.linalg import eigh
    eps = np.finfo(float).eps
    for matrix in (plus, inverse):
        if np.max(abs(matrix-matrix.T)) > 64*eps*max(1.,np.max(abs(matrix))):
            return None
    try:
        mu, vectors = eigh(inverse, plus)
    except (np.linalg.LinAlgError, MemoryError, ValueError):
        return None
    if not (mu[0]>0 and omega_max**2*mu[-1]<.9):
        return None
    projected = vectors.T @ d
    tol = 128*eps*np.max(abs(d))
    def solve(omega):
        w2 = omega**2
        x = vectors @ (projected/(1-w2*mu[:,None]))
        residual = d-(plus@x-w2*(inverse@x))
        if not np.max(abs(residual)) <= tol:
            return None
        # The stationary form cancels first-order error in the trial solution.
        return 4*(d.T@x+x.T@residual)
    return solve


def _response_tensor(a, b, d, omega_max, frequency_count=0):
    """Exact TDHF equations with a common sub-resonance interval check."""
    import numpy as np
    minus, plus = a-b, a+b
    def bound(matrix):
        # Also bounds the norm of the symmetric matrix read from its lower triangle.
        return len(matrix)*float(np.max(np.abs(matrix)))
    require(_positive_with_margin(minus,1e-7,bound(minus)) or np.linalg.eigvalsh(minus)[0]>1e-7,
            "Unstable RHF singlet response")
    inverse = None
    interval = False
    modes = None
    scale0 = bound(plus)
    stable = _positive_with_margin(plus,1e-6,scale0)
    def tensor(omega=0.):
        nonlocal inverse,interval,modes
        mat = plus
        checked = stable
        if omega:
            if inverse is None:
                inverse = np.linalg.inv(minus)
                # M(w) is affine in w². Its interior is a convex combination
                # of M(0) and M(w_max), even if inv(minus) has roundoff.
                if stable and omega_max>0:
                    correction = omega_max**2*inverse
                    scale = scale0+bound(correction)
                    interval = (_positive_with_margin(plus,1e-6,scale) and
                                _positive_with_margin(plus-correction,1e-6,scale))
                    if interval and frequency_count>=60 and len(plus)>=32:
                        modes = _response_modes(plus,inverse,d,omega_max)
            checked = interval and abs(omega)<=omega_max
            if checked and modes is not None:
                result = modes(omega)
                if result is not None:
                    return result
                modes = None
            mat = plus-omega**2*inverse
        require(checked or np.linalg.eigvalsh(mat)[0]>1e-6,
                "Response pole or instability. Try longer wavelengths")
        return 4*d.T@np.linalg.solve(mat,d)
    return tensor


def _field_solver(ref):
    """Reuse the RHF configuration without creating a temp file for every field."""
    from pyscf import scf
    if type(ref) is scf.hf.RHF and ref.chkfile is None:
        # PySCF's public copy() returns a shallow view. Only the molecule
        # and the in-core ERIs should be shared between field calculations.
        mf = ref.copy()
        mf.__dict__.pop("_chkfile",None)
        mf._opt = {None:None}
        mf.scf_summary = {}
        mf.mo_energy = mf.mo_coeff = mf.mo_occ = None
        mf.cycles, mf.e_tot, mf.converged = 0, 0., False
    else:
        mf = scf.RHF(ref.mol)
        mf.chkfile = None
        mf._eri = ref._eri
        mf.conv_tol, mf.conv_tol_grad = ref.conv_tol, ref.conv_tol_grad
    return mf


def _field_state(ref, h, overlap, trial, nocc, cycles, v0=None):
    """Rebuild J/K twice using the ordinary solver, independently of the pair map."""
    import numpy as np
    mol = ref.mol
    mf = _field_solver(ref)
    mf.get_hcore = lambda *args: h
    if v0 is None:
        v0 = mf.get_veff(mol,trial)
    f0 = h + v0
    eps, c = mf.eig(f0,overlap)
    occ = mf.get_occ(eps,c)
    if (not np.array_equal(occ,ref.mo_occ) or not np.isfinite(eps).all()
            or eps[nocc]-eps[nocc-1] < .05):
        return None
    dm = mf.make_rdm1(c,occ)
    v = mf.get_veff(mol,dm)
    energy = float(mf.energy_tot(dm,h,v))
    # Bound the exact HF energy change between consecutive projectors.
    # In the eigenbasis of F0, the linear term is bounded by twice its
    # spectral width times the old occupied weight in the new virtual
    # space. Compute this weight as ||P_old[:,virt]||² to avoid subtracting
    # two nearly equal O(N) traces. Retain the quadratic term explicitly.
    sc = overlap@c
    leakage = np.linalg.norm(sc.T@trial@sc[:,nocc:]*.5)**2
    de = 2*np.ptp(eps)*leakage + .5*abs(np.einsum("ij,ji",dm-trial,v-v0))
    gradient = np.linalg.norm(mf.get_grad(c,occ,h+v))
    # Principal angles between the two occupied spaces, invariant to MO signs.
    singular = np.linalg.svd(ref.mo_coeff[:,:nocc].T@overlap@c[:,:nocc],compute_uv=False)
    if not (math.isfinite(energy) and de<mf.conv_tol and gradient<mf.conv_tol_grad
            and np.min(singular)>.995 and np.max(np.abs(dm-trial))<1.e-9):
        return None
    mf.mo_energy, mf.mo_coeff, mf.mo_occ = eps, c, occ
    mf.converged, mf.cycles, mf.e_tot = True, cycles, energy
    return mf


@lru_cache(maxsize=1)
def _pair_backend(path):
    """Resolve the local implementation once. No molecule or matrix is cached."""
    import runpy
    module = runpy.run_path(str(path))
    return module.get('_pair_maps'), module.get('_native_module')


@lru_cache(maxsize=2)
def _small_pair_indices(n):
    """Index the three RHF contractions directly in an eightfold packed ERI."""
    import numpy as np
    require(3<=n<20, "Small response map requires 3 to 19 AOs")
    def packed(i,j):
        hi=np.maximum(i,j)
        return hi*(hi+1)//2+np.minimum(i,j)
    i,j=np.tril_indices(n)
    p=np.arange(len(i))
    # Column kl is the coefficient of Dkl (twice Dkl for k != l).
    coul=packed(p[:,None],p)
    first=packed(packed(i[:,None],i),packed(j[:,None],j))
    second=packed(packed(i[:,None],j),packed(j[:,None],i))
    for index in (coul,first,second):index.flags.writeable=False
    return coul,first,second


def _response_charge(path, eri, n, scratch_bytes):
    """Form J-K/2 once, then retain the dense map for batched products."""
    if 3<=n<20:
        # Retain only index permutations. Displacements use their own ERIs.
        j,k1,k2=_small_pair_indices(n)
        return eri[j]-.25*(eri[k1]+eri[k2])
    build, load = _pair_backend(path)
    if load and scratch_bytes >= eri.nbytes:
        exchange = load().get("half_exchange")
        half = exchange(eri,n) if exchange else None
        if half is not None:
            import numpy as np
            from pyscf import lib
            return lib.unpack_tril(np.subtract(eri,half,out=half))
    return build(eri,n,False)[0] if build else None


def _field_batch(ref, cores, curvature, factor=None):
    """Solve nearby closed-shell states using the common static RHF Jacobian.

    Each row has its own occupied graph X=Co+Cv*T.T, complementary space
    Y=Cv-Co*T and nonlinear residual X.T@F[D]@Y. Only the preconditioner is
    frozen. A failed check returns the entire stencil to ordinary RHF.
    """
    from pathlib import Path
    import numpy as np
    from scipy.linalg import cho_factor, cho_solve
    n = ref.mol.nao_nr()
    nocc = ref.mol.nelectron//2
    p = n*(n+1)//2
    path = Path(__file__).resolve().with_name("aether_scf.py")
    empty = [None]*len(cores)
    memory = 8*(p*(p+1)//2+p*p+5*n**3+14*len(cores)*n*n+3*curvature.size)
    if n<20:memory+=8*10*p*p
    if (n<3 or ref._eri is None or ref._eri.shape!=(p*(p+1)//2,)
            or ref._eri.dtype!=np.float64 or memory>ref.max_memory*1e6*.25
            or (factor is None and ref.mo_energy[nocc]-ref.mo_energy[nocc-1]<.05) or not path.is_file()
            or getattr(ref,"with_df",None) is not None or hasattr(ref,"xc")):
        return empty
    try:
        if factor is None:
            factor = cho_factor(curvature,lower=True)
        overlap = ref.get_ovlp()
        c = ref.mo_coeff
        if np.max(np.abs(c.T@overlap@c-np.eye(n)))>1.e-11:
            return empty
        co, cv = c[:,:nocc], c[:,nocc:]
        # The single displaced-state route amortizes a packed Rust build.
        # Multiple field vectors showed no consistent end-to-end gain.
        scratch = ref.max_memory*1e6*.25-memory if len(cores)==1 else 0
        charge = _response_charge(path,ref._eri,n,scratch)
        if charge is None:
            return empty
        from pyscf import lib
        i,j = np.tril_indices(n)
        weights = np.where(i==j,1.,2.)
        lookup = lib.square_mat_in_trilu_indices(n)
        t = np.zeros((len(cores),nocc,n-nocc))
        previous = np.full(len(t),np.inf)
        for cycle in range(1,13):
            x = co+cv@t.transpose(0,2,1)
            y = cv-co@t
            xt = x.transpose(0,2,1)
            density = (2*x)@np.linalg.solve(xt@overlap@x,xt)
            potential = (charge@(weights*density[:,i,j]).T).T
            fock = cores + potential[:,lookup]
            residual = (xt@fock@y).reshape(len(t),-1)
            norm = np.linalg.norm(residual,axis=1)
            if np.max(norm)<5.e-13:
                # Evaluate all trial J/K matrices with the standard integral
                # backend, independently of the iterative pair map.
                v0 = ref.get_veff(ref.mol,density) if len(cores)>1 else [None]
                return [_field_state(ref,h,overlap,d,nocc,cycle,v)
                        for h,d,v in zip(cores,density,v0)]
            if not np.all(norm<np.maximum(5.e-13,previous*.85)):
                return empty
            t -= cho_solve(factor,residual.T).T.reshape(t.shape)
            if np.max(np.linalg.norm(t,axis=(1,2)))>.095:
                return empty
            previous = norm
    except (np.linalg.LinAlgError,MemoryError):
        return empty
    return empty


def _displaced_state(ref, mol, curvature, factor):
    """Transport only the occupied basis. Recompute all integrals at mol."""
    import numpy as np
    from scipy.linalg import solve_triangular
    from pyscf import scf
    seed = scf.RHF(mol)
    seed.chkfile = None
    seed.conv_tol, seed.conv_tol_grad = ref.conv_tol, ref.conv_tol_grad
    if not seed._is_mem_enough():
        return None
    try:
        # Cholesky preserves the span of the leading occupied columns.
        c = ref.mo_coeff
        lower = np.linalg.cholesky(c.T@seed.get_ovlp()@c)
        seed.mo_coeff = solve_triangular(lower,c.T,lower=True).T
        seed.mo_occ = ref.mo_occ
        seed._eri = mol.intor("int2e",aosym="s8")
        h = seed.get_hcore()
        return _field_batch(seed,h[None],curvature,factor)[0]
    except (MemoryError,np.linalg.LinAlgError):
        return None


def _displaced_ab(mf):
    """Real closed-shell singlet TDHF with the displaced state's own s8 ERIs."""
    import numpy as np
    from pyscf import ao2mo
    c = mf.mo_coeff
    k = mf.mol.nelectron//2
    n = c.shape[1]
    # The field memory guard has already admitted a square AO-pair matrix.
    # Include PySCF's non-compact transformation work arrays as well.
    if 8*(4*k*n**3+3*n**4//8) > mf.max_memory*1.e6*.25:
        return None
    try:
        eri = ao2mo.incore.general(mf._eri,(c[:,:k],c,c,c),compact=False).reshape(k,n,n,n)
        coulomb = eri[:,k:,:k,k:]
        a = 2*coulomb-eri[:,:k,k:,k:].transpose(0,3,1,2)
        b = 2*coulomb-coulomb.transpose(2,1,0,3)
        gaps = mf.mo_energy[k:]-mf.mo_energy[:k,None]
        a = a.reshape(gaps.size,gaps.size)
        a.flat[::gaps.size+1] += gaps.ravel()
        return a,b.reshape(a.shape)
    except MemoryError:
        return None


def run_series(template, variants):
    """Evaluate a fixed electronic system for multiple spectroscopic settings.

    Validate the entire series before importing a backend or starting SCF.
    Every cache is local to this call. A geometry or electronic method change
    requires a new call, even when only one coordinate changes.
    """
    validate(template)
    require(isinstance(variants,list) and variants,"Supply at least one response variant")
    allowed={"masses","temperature","laserNM","wavelengthsNM","displacement","width"}
    jobs=[]
    for variant in variants:
        require(isinstance(variant,dict) and not set(variant)-allowed,
                "Vary only masses, temperature, laserNM, wavelengthsNM, displacement or width")
        jobs.append(validate({**template,**variant}))
    return _calculate(jobs)


def run(obj):
    if isinstance(obj,dict) and obj.get("format")=="aether.response.series.v1":
        require(set(obj)=={"format","template","variants"},"Expected template and variants")
        return run_series(obj["template"],obj["variants"])
    return _calculate([validate(obj)])["results"][0]


def _calculate(jobs):
    from copy import deepcopy
    s=jobs[0]
    for name in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[name]=str(s["cores"])
    import numpy as np
    from scipy.constants import physical_constants
    from pyscf import gto,lib,scf,__version__
    from pyscf.hessian.thermo import harmonic_analysis
    from pyscf.tdscf.rhf import get_ab

    lib.num_threads(s["cores"])
    bohr=physical_constants["Bohr radius"][0]*1e10
    hartree_cm=physical_constants["hartree-inverse meter relationship"][0]/100
    mol=gto.M(atom=[(a["el"],tuple(a[k] for k in "xyz")) for a in s["atoms"]],basis=s["basis"],charge=s["charge"],
              spin=0,verbose=0,max_memory=s["memoryMB"],unit="Angstrom")
    nocc=mol.nelectron//2
    n=mol.nao_nr()
    ntr=nocc*(n-nocc)
    require(0<ntr<=512 and n<=160, "Use a smaller molecule or basis (160 AOs, 512 occupied-virtual pairs)")
    calls=0
    first_veff=None

    def solve(m,guess=None,field=None):
        nonlocal calls
        calls+=1
        mf=_field_solver(ref) if field is not None and m is mol else scf.RHF(m)
        mf.chkfile=None
        mf.conv_tol=1.e-13
        mf.conv_tol_grad=1.e-10
        mf.max_cycle=150
        if field is not None:
            # Only the one-electron Hamiltonian changes in a uniform field.
            # A direct reference has no stored ERIs. Never force allocation.
            require(m is mol, "Field integrals require the reference geometry")
            mf._eri=ref._eri
            hcore=core+np.einsum("x,xij->ij",field,position)
            mf.get_hcore=lambda *args: hcore
            if mf._eri is not None and guess is dm:
                # Every electric field starts from the very same frozen
                # reference density. Only its first in-core J/K is shared.
                original=mf.get_veff
                def first_potential(mol_arg=None,density=None,*args,**kwargs):
                    nonlocal first_veff
                    mf.__dict__.pop('get_veff',None)
                    if mol_arg is mol and density is dm and not args and not kwargs:
                        if first_veff is None:
                            first_veff=original(mol_arg,density)
                        result=first_veff.copy()
                        if hasattr(first_veff,'__dict__'):
                            result=lib.tag_array(result,**vars(first_veff))
                        return result
                    return original(mol_arg,density,*args,**kwargs)
                mf.get_veff=first_potential
        mf.kernel(dm0=guess)
        require(mf.converged and np.isfinite(mf.e_tot), "RHF did not converge")
        return mf

    ref=solve(mol)
    core=ref.get_hcore()
    position=mol.intor("int1e_r",comp=3)
    dm=ref.make_rdm1()
    e0=float(ref.e_tot)
    step=s["field"]
    dirs=np.eye(3)*step
    alpha=np.empty((3,3))
    beta=np.empty((3,3,3))

    # Test stability up to the largest requested frequency, including every
    # laser. No reuse across different molecular Hamiltonians or field steps.
    frequencies=dict.fromkeys(w for job in jobs for w in job["wavelengthsNM"])
    if s["raman"]:
        frequencies.update(dict.fromkeys(job["laserNM"] for job in jobs))
    curvature=None
    def response(mf,displaced=False):
        nonlocal curvature
        # Closed-shell TDHF. Eliminate X-Y from the coupled singlet response.
        blocks=_displaced_ab(mf) if displaced else None
        if blocks is None:
            blocks=get_ab(mf)
        a,b=(v.reshape(ntr,ntr) for v in blocks)
        c=mf.mo_coeff
        require(c.shape[1]==n,"Linearly dependent basis")
        r=position if mf.mol is mol else mf.mol.intor("int1e_r",comp=3)
        dipoles=np.einsum("xij,ip,jq->pqx",r,c[:,:nocc],c[:,nocc:],optimize=True)
        d=dipoles.reshape(ntr,3)
        omega_max=1e7/min(frequencies)/hartree_cm if frequencies and mf is ref else 0.
        # Even small matrices benefit from sharing the RHF response among
        # all 19 electric fields. Leave minimal two-AO calculations alone.
        if mf is ref and ref._eri is not None and n>=3:
            curvature=a+b
        return _response_tensor(a,b,d,omega_max,len(frequencies) if mf is ref else 0)

    polar=response(ref)
    static=polar()
    field_states={}
    if curvature is not None:
        # Refine the centre with the same residual target as the 18 fields.
        # A small error in the centre dipole is amplified by 2/step**2 in beta.
        fields=[np.zeros(3)]
        for i,x in enumerate(dirs):
            fields.extend((x,-x))
            for y in dirs[:i]:
                fields.extend((x+y,x-y,y-x,-x-y))
        cores=np.array([core+np.einsum("x,xij->ij",f,position) for f in fields])
        states=_field_batch(ref,cores,curvature)
        if all(state is not None for state in states):
            # Never mix partially accepted fields with ordinary SCF states.
            dip=states[0].dip_moment(unit="AU",verbose=0)
            field_states={tuple(f):state for f,state in zip(fields[1:],states[1:])}
            calls+=len(field_states)
    if not field_states:
        dip=ref.dip_moment(unit="AU",verbose=0)

    def induced(field):
        state=field_states[tuple(field)] if field_states else solve(mol,dm,field)
        return state.dip_moment(unit="AU",verbose=0)-dip

    for i,x in enumerate(dirs):
        plus,minus=induced(x),induced(-x)
        alpha[:,i]=(plus-minus)/(2*step)
        beta[:,i,i]=(plus+minus)/step**2
        for j,y in enumerate(dirs[:i]):
            cross=induced(x+y)-induced(x-y)-induced(y-x)+induced(-x-y)
            beta[:,i,j]=beta[:,j,i]=cross/(4*step**2)

    residual=float(np.linalg.norm(alpha-static)/max(np.linalg.norm(static),1.e-12))
    require(residual<.005, "Static response failed the TDHF cross-check. Review SCF, field and geometry")
    spectral={}
    for wavelength in frequencies:
        omega=1e7/wavelength/hartree_cm
        tensor=polar(omega)
        spectral[wavelength]=dict(photonHa=omega,alphaAU=tensor.tolist(),isotropicAU=float(np.trace(tensor)/3))
    asymmetry=float(max(np.max(np.abs(beta-beta.transpose(1,0,2))),np.max(np.abs(beta-beta.transpose(2,1,0)))))
    common=dict(format="aether.response.result.v1",method="RHF",pyscfVersion=__version__,
                energyHa=e0,dipoleAU=dip.tolist(),alphaAU=alpha.tolist(),alphaTDHFAU=static.tolist(),
                alphaRelativeMismatch=residual,betaAU=beta.tolist(),betaPermutationMismatchAU=asymmetry,
                isotropicAU=float(np.trace(alpha)/3),warnings=[],
                fieldSCF=dict(method="batchedRHF" if field_states else "ordinaryRHF",
                              refinedCenter=bool(field_states),fields=18))
    if asymmetry>max(.02,np.max(abs(beta))*.02):
        common["warnings"].append("Large beta permutation mismatch. Check convergence with a smaller field.")
    fixed_calls=calls
    if s["raman"]:
        grad=float(np.max(np.abs(ref.nuc_grad_method().kernel())))
        if grad>1.e-4:
            common["warnings"].append("Geometry is not stationary at this level. Optimize before interpreting modes.")
        natural=mol.atom_mass_list(isotope_avg=True)
        factor=None
        if field_states:
            from scipy.linalg import cho_factor
            factor=cho_factor(curvature,lower=True)
        hessian=ref.Hessian().kernel()
        xyz=mol.atom_coords()

    # This is a clamped-nuclei electronic Hessian. Mass weighting and each
    # finite difference are recomputed for every distinct isotopic problem.
    def displaced_modes(masses,dq):
        info=dict(acceleratedDisplacements=0)
        vib=harmonic_analysis(mol,hessian,imaginary_freq=False,mass=masses)
        line_data=[]
        for i,(nu,mode) in enumerate(zip(vib["freq_wavenumber"],vib["norm_mode"]),1):
            # norm_mode carries 1/sqrt(u). dq is in Å sqrt(u). The result is Å²/sqrt(u).
            offset=mode*dq/bohr
            def at(coords):
                nonlocal calls
                # Keep all displacements in the original Cartesian frame.
                moved=mol.set_geom_(coords,unit="Bohr",inplace=False)
                if factor is not None:
                    state=_displaced_state(ref,moved,curvature,factor)
                    if state is not None:
                        info["acceleratedDisplacements"]+=1
                        calls+=1
                        return response(state,True)()
                return response(solve(moved,dm))()
            r=(at(xyz+offset)-at(xyz-offset))*(bohr**3/(2*dq))
            mean=np.trace(r)/3
            anis2=1.5*np.sum((r-np.eye(3)*mean)**2)
            activity=float(45*mean**2+7*anis2)
            line_data.append((i,nu,activity,r.tolist()))
        return info,line_data

    modes={}
    results=[]
    for job in jobs:
        result=deepcopy(common)
        result["settings"]=deepcopy(job)
        result["dynamic"]=[dict(wavelengthNM=w,**deepcopy(spectral[w])) for w in job["wavelengthsNM"]]
        # Preserve the standalone result contract. The series reports how
        # many distinct SCF points actually had to be evaluated.
        result["scfCalls"]=fixed_calls
        if s["raman"]:
            masses=np.where(job["masses"],job["masses"],natural) if job["masses"] else natural
            key=(tuple(masses),job["displacement"])
            if key not in modes:
                modes[key]=displaced_modes(masses,job["displacement"])
            info,lines=modes[key]
            result["ramanSCF"]=info.copy()
            result["scfCalls"]+=2*len(lines)
            line_data=[]
            for i,nu,activity,r in lines:
                shift=1e7/job["laserNM"]-nu
                weight=activity*(shift/1e4)**4/(nu*(-np.expm1(-1.438776877*nu/job["temperature"]))) if nu>1 and shift>0 else 0.
                line_data.append(dict(mode=i,frequency=float(nu),activityA4perU=activity,
                                      tensorA2perSqrtU=deepcopy(r),relative=float(weight)))
            if any(l["frequency"]<=1 for l in line_data):
                result["warnings"].append("Imaginary modes and modes at or below 1 cm^-1 have zero plotted intensity.")
            peak=max([x["relative"] for x in line_data]+[0.])
            for row in line_data:
                row["relative"]=100*row["relative"]/peak if peak>0 else 0.
            result.update(lines=line_data,masses=masses.tolist(),maxGradientHaPerBohr=grad)
        results.append(result)
    return dict(format="aether.response.series.result.v1",results=results,
                work=dict(scfPoints=calls,independentSCFPoints=sum(r["scfCalls"] for r in results),
                          electronicHessians=int(s["raman"]),displacementSets=len(modes),
                          distinctFrequencies=len(spectral)))


if __name__=="__main__":
    if len(sys.argv)==2:
        with open(sys.argv[1],encoding="utf-8-sig") as src:
            args=json.load(src)
    elif len(sys.argv)==1:
        args=json.load(sys.stdin.buffer)
    else:
        raise SystemExit("Pass one JSON file or use standard input")
    print(json.dumps(run(args),allow_nan=False,separators=(",",":")))
