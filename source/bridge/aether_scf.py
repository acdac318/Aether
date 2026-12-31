"""Aether SCF. Real molecular RHF/UHF and RKS/UKS orbital updates.

The backend supplies integrals, XC and the unshifted final eigenproblem.
Imported by path in the isolated local worker and Python kit.
"""
from concurrent.futures import ThreadPoolExecutor
import contextlib
from inspect import getattr_static
from functools import lru_cache
import mmap
from pathlib import Path
import math
import os
import runpy
import time

import numpy as np
from pyscf import gto, lib


_policy=runpy.run_path(str(Path(__file__).with_name('scf_control.py')))
trend=_policy['trend']
_reached=_policy['reached']


@lru_cache(maxsize=1)
def _native_module():
    """Load the installed package or this worker's own bridge, never cwd."""
    if __package__:
        from . import desktop_native
        return vars(desktop_native)
    path=Path(__file__).with_name('desktop_native.py')
    if path.is_file():
        return runpy.run_path(str(path))
    return {}


@lru_cache(maxsize=4)
def _vwn(evaluate,config):
    load=_native_module().get('vwn_functions')
    return load(evaluate,config) if load else None


@lru_cache(maxsize=32)
def _atomic_seed(symbol, record, optimize):
    """Element-only ANO shells. The exact record bytes key this bounded cache."""
    from pyscf.scf import atom_hf
    shells=gto.basis.parse_nwchem.parse(record.decode('ascii'),symbol,optimize=optimize)
    core=[]
    populations=[]
    for l in range(4):
        if shells[l][0]!=l:
            raise ValueError('Unexpected ANO shell order')
        filled,fraction=atom_hf.frac_occ(symbol,l)
        populations.extend(np.repeat([2]*filled+[fraction],2*l+1))
        core.append([l]+[row[:filled+2] for row in shells[l][1:]])
    return core,np.asarray(populations)


@lru_cache(maxsize=32)
def _seed_template(labels,records,optimize,normalize):
    """Normalized ANO arrays at the origin. Never retain input coordinates."""
    core={}
    occ={}
    for label,symbol,record in records:
        core[label],occ[label]=_atomic_seed(symbol,record,optimize)
    atm,bas,env=gto.mole.make_env([(label,(0.,0.,0.)) for label in labels],core,[])
    ptr=atm[:,gto.PTR_COORD,None]+np.arange(3)
    return atm,bas,env,ptr,np.concatenate([occ[label] for label in labels])


def _plain_reference(mf):
    from pyscf import scf
    if type(mf) in (scf.hf.RHF, scf.uhf.UHF):
        return True
    from pyscf import dft
    return type(mf) in (dft.rks.RKS, dft.uks.UKS)


def _indexed_minao(mf,metric=None,vertical=None):
    """Build the same all-electron MINAO density from indexed atomic records.

    Map the table once per initial guess. Only atomic data are memoized.
    Reproject at the actual geometry and current AO basis every time. Leave
    custom guess providers, external basis aliases, ECP and ghosts to PySCF.
    """
    from pyscf import scf
    from pyscf.scf import addons
    mol=mf.mol
    if (type(mol) is not gto.Mole or not mol.natm or mol._ecp or mol._pseudo
            or not _plain_reference(mf)
            or 'get_init_guess' in vars(mf) or 'init_guess_by_minao' in vars(mf)
            or not isinstance(mf.init_guess,str) or mf.init_guess!='minao'
            or gto.basis.ALIAS.get('ano')!='ano.dat'
            or Path('ano').is_file()):
        return None
    symbols=[mol.atom_symbol(i) for i in range(mol.natm)]
    if any(not 1<=z<=18 for z in mol.atom_charges()):
        return None
    records=[]
    try:
        path=Path(gto.basis._BASIS_DIR)/'ano.dat'
        with path.open('rb') as handle, mmap.mmap(handle.fileno(),0,access=mmap.ACCESS_READ) as table:
            for label,symbol in dict(zip(symbols,mol.elements)).items():
                start=table.find(b'\n'+symbol.encode('ascii')+b'    S')
                if start<0:
                    return None
                end=table.find(b'\n#BASIS SET:',start)
                if end<0:
                    return None
                records.append((label,symbol,table[start+1:end]))
        get_template=_seed_template if len(symbols)<=64 else _seed_template.__wrapped__
        atm,bas,env,ptr,pop=get_template(tuple(symbols),tuple(records),
                                         gto.basis.OPTIMIZE_CONTRACTION,gto.mole.NORMALIZE_GTO)
    except (OSError,ValueError,AttributeError,IndexError,KeyError):
        return None
    source=gto.Mole()
    source._atm,source._bas,source._env=atm,bas,env.copy()
    source._env[ptr]=[a[1] for a in mol._atom]
    source._built=True
    populations=pop.copy()
    if metric is None:
        coeff=addons.project_mo_nr2nr(source,np.eye(source.nao),mol)
    elif (vertical is not None and vertical.get('seedTemplate') is env
            and np.array_equal(vertical['sourceEnv'],source._env)):
        coeff=vertical['projection'].copy()
    else:
        # The projection and SCF kernel use the same overlap cutoff. Reuse
        # the checked orthogonalizer at this specific geometry and basis.
        x=metric[1]
        mixed=gto.intor_cross('int1e_ovlp',mol,source)
        coeff=x.dot(x.T.dot(mixed))
        if (vertical is not None and 2*source._env.size+coeff.size<=7*len(x)**2):
            vertical.update(seedTemplate=env,sourceEnv=source._env,projection=coeff.copy())
    density=lib.tag_array(lib.dot(coeff*populations,coeff.conj().T),
                          mo_coeff=coeff,mo_occ=populations)
    if mf.istype('UHF'):
        half=density*.5
        return np.asarray(scf.uhf._break_dm_spin_symm(mol,(half,half),mf.init_guess_breaksym))
    return density


@lru_cache(maxsize=4)
def _hf_transforms(dll):
    import ctypes as ct
    mix=getattr(dll,'aether_diis_fock_v1',None)
    pair=getattr(dll,'aether_spin_pair_v1',None)
    if mix is not None:
        mix.argtypes=[ct.c_void_p]*3+[ct.c_size_t]*2
        mix.restype=ct.c_int
    if pair is not None:
        pair.argtypes=[ct.c_void_p]*2+[ct.c_size_t,ct.c_int]
        pair.restype=ct.c_int
    return mix,pair


def _hf_native():
    loader=_native_module().get('kernel_library')
    return _hf_transforms(loader() if loader else None)


class Mixer:
    """Rank-revealing history selection and guarded extrapolation."""
    def __init__(self, limit):
        self.rows = []
        self.limit = limit
        self.mix=_hf_native()[0]

    @staticmethod
    def _independent(gram):
        """Try a whole-matrix Cholesky before selective rank reduction.

        Match the existing normalized pivot test. Near singularity,
        fall back to the ordered updates so later rows can still enter.
        """
        n=len(gram)
        if n>=3:
            try:
                test=gram.copy()
                np.fill_diagonal(test,1.)
                if np.linalg.cholesky(test).diagonal().min()>1.e-3:
                    return list(range(n))
            except np.linalg.LinAlgError:
                pass
        L=np.zeros_like(gram)
        keep=[]
        for i in range(n):
            for k,j in enumerate(keep):
                L[i,k]=(gram[i,j]-L[i,:k]@L[j,:k])/L[j,k]
            pivot=1-L[i]@L[i]
            if pivot>1.e-9:
                L[i,len(keep)]=math.sqrt(pivot)
                keep.append(i)
        return keep

    def update(self, f, residual, kind):
        if kind == 'stalled' and len(self.rows)>=self.limit:
            # Release old nearly collinear steps instead of pinning the
            # smallest historical residual across a flat spin direction.
            self.rows = self.rows[-2:]
        if kind == 'diverging' and len(self.rows) > 2:
            self.rows = sorted(self.rows, key=lambda x:x[2])[:2]
        norm = float(np.linalg.norm(residual))
        stored=f.copy()
        if self.mix is not None and (stored.dtype!=np.float64 or stored.size<512 or
                not stored.flags.c_contiguous or not stored.flags.aligned or
                (self.rows and self.rows[0][0].shape!=stored.shape)):
            self.mix=None
        self.rows.append((stored, residual.copy(), norm, stored.ctypes.data if self.mix else 0))
        if len(self.rows) > self.limit:
            self.rows.pop(0)
        if len(self.rows) == 1 or norm < 1e-15:
            return f, 1
        # The newest direction is mandatory. Remove redundant or stale ones
        # in the small normalized Gram matrix without QR of AO-sized arrays.
        rows = [self.rows[-1]] + sorted((r for r in self.rows[:-1] if 1e-18 < r[2] < norm*1e5),
                                         key=lambda r:r[2])
        r = np.asarray([row[1] for row in rows])
        lengths = np.asarray([row[2] for row in rows])
        gram = (r @ r.T)/lengths[:,None]/lengths[None,:]
        keep=self._independent(gram)
        while len(keep)>1:
            if len(keep)==len(rows):
                inv=norm/lengths
                matrix=gram
            else:
                inv=norm/lengths[keep]
                matrix=gram[np.ix_(keep,keep)]
            try:
                z = np.linalg.solve(matrix+np.eye(len(keep))*1.e-12,inv)*inv
                total=z.sum()
                if total>0 and np.abs(z).sum() <= (80 if kind=='stalled' else 24)*total:
                    weights=z/total
                    if self.mix is not None and len(keep)>2:
                        ptrs=np.asarray([rows[i][3] for i in keep],dtype=np.uintp)
                        result=np.empty(f.shape,dtype=np.float64)
                        if (weights.dtype==np.float64 and weights.flags.c_contiguous and
                                self.mix(ptrs.ctypes.data,weights.ctypes.data,result.ctypes.data,
                                         result.size,len(keep))==0):
                            return result,len(keep)
                    return sum(w*rows[i][0] for i,w in zip(keep,weights)), len(keep)
            except np.linalg.LinAlgError:
                pass
            keep.pop()
        return f, 1


def occupied(c, occ):
    return [mat[:,mask>0] for mat, mask in zip(np.asarray(c).reshape(-1,*c.shape[-2:]),
                                               np.asarray(occ).reshape(-1,occ.shape[-1]))]


def match(left, right, overlap):
    if len(left)!=len(right) or any(x.shape[1]!=y.shape[1] for x,y in zip(left,right)):
        return 0.
    return float(min([1.]+[np.linalg.svd(x.T @ overlap @ y,compute_uv=False)[-1]
                        for x,y in zip(left,right) if x.shape[1]]))


class PathMemory:
    """Use one instance for one method, basis, spin branch and atom order."""
    def __init__(self):
        api=runpy.run_path(str(Path(__file__).with_name('predictive_scf.py')))
        self.geometry_response=False
        self.history=api['History']('ridge')
        self.maps=api['overlap_maps']
        self._base_maps=self.maps
        self.last=None
        self.signature=None

    def guess(self, mf, *, _trial=None):
        m=mf.mol
        tag=(tuple(m.atom_charges()),m.charge,m.spin,repr(m._basis),repr(m._ecp),m.cart,
             type(mf).__name__,getattr(mf,'xc',None),getattr(getattr(mf,'grids',None),'level',None))
        if tag!=self.signature:
            self.last=None
            self.history.entries.clear()
            self.signature=tag
        overlap=mf.get_ovlp()
        root,inv=self.maps(overlap)
        if _trial is not None:
            # Local to one call to solve. Never keep a geometry's metric
            # in the trajectory history or share it with another branch.
            _trial.update(overlap=overlap, root=root)
        return self.history.guess(m.atom_coords(unit='Angstrom'),inv)

    def commit(self, mf, result, *, _root=None):
        sub=occupied(mf.mo_coeff,mf.mo_occ)
        if self.last:
            old, before=self.last
            score=match(before,sub,gto.intor_cross('int1e_ovlp',old,mf.mol))
            result['referenceOverlap']=score
            if score<.92:
                result['warnings'].append('branch-change')
        if result['warnings'] or not mf.converged:
            self.history.entries.clear()
            return
        self.last=(mf.mol.copy(),sub)
        if len(sub)==1:
            root=_root if _root is not None else self.maps(mf.get_ovlp())[0]
            self.history.learn(mf.mol.atom_coords(unit='Angstrom'),root@sub[0],result['trace'][-1]['gapHa'])


def _triangular_exchange(eri,n,i,j,lookup):
    """Assemble K/2 directly in s8 order, retaining one AO panel at a time."""
    native=_native_module().get('half_exchange')
    if native is not None:
        result=native(eri,n)
        if result is not None:
            return result
    ids=np.arange(len(i)+1)
    offsets=ids*(ids+1)//2
    result=np.empty_like(eri)
    for q in range(1,n+1):
        # a = q-1 is the largest AO. The rows for (a,0)...(a,a)
        # start at offsets of the corresponding triangular pair indices.
        start,stop=offsets[q-1:q+1]
        rows=offsets[start:stop]
        ii,jj=i[:stop],j[:stop]
        # X[b,i,j] = (ai|bj). Pair (ai) comes last in packed order
        # unless b or j equals a. Restore those two boundary faces from
        # the same symmetric (ai|aj) block, keeping the input immutable.
        x=eri[rows[None,:,None]+lookup[:q,None,:q]]
        x[-1,ii,jj]=x[-1,jj,ii]=eri[rows[ii]+start+jj]
        x[:,:,-1]=x[-1]
        sym=(x+x.swapaxes(1,2))[:,ii,jj]
        np.concatenate([row[:start+b+1] for b,row in enumerate(sym)],
                       out=result[offsets[start]:offsets[stop]])
        del x,sym
    result*=.25
    return result


@lru_cache(maxsize=32)
def _eigen_workspace(n):
    from scipy.linalg.lapack import dsyevr_lwork
    w,iw,info=dsyevr_lwork(n,lower=True)
    if info:
        raise ValueError("Failed to query DSYEVR workspace")
    return int(w),int(iw)


def _real_eigh(original):
    """Keep the full EVP and original phase rule, cache fixed-size queries."""
    from scipy.linalg.lapack import dsyevr
    from pyscf.scf.hf import _adjust_phase_

    def solve(h,s,overwrite=False,x=None):
        if x is None or x.dtype!=np.float64 or h.dtype!=np.float64:
            return original(h,s,overwrite,x)
        reduced=x.T.dot(h).dot(x)
        if not np.isfinite(reduced).all():
            raise ValueError('Nonfinite Fock matrix')
        n=x.shape[1]
        w,iw=_eigen_workspace(n)
        values,vectors,m,_,info=dsyevr(reduced,lower=True,lwork=w,liwork=iw,overwrite_a=True)
        if info or m!=n:
            return original(h,s,overwrite,x)
        return values,_adjust_phase_(x.dot(vectors))
    return solve


def _pulay_mix(history,h,w,v):
    """PySCF 2.15.1 signed rank rule on a real in-core error history."""
    rhs = np.zeros(len(w))
    rhs[0] = 1.
    if np.any(abs(w)<1.e-14):
        keep = abs(w)>1.e-14
        sub = v[:,keep]
        coefficients = np.dot(sub*(1./w[keep]), np.dot(sub.T,rhs))
    else:
        coefficients = np.linalg.solve(h,rhs)
    out = np.zeros(history.get_vec(0).size)
    for i,c in enumerate(coefficients[1:]):
        out += history.get_vec(i)*c
    return out


@lru_cache(maxsize=1)
def _guarded_cdiis_type():
    """Retry only a failed small, real PySCF Pulay eigensolve in this SCF."""
    from pyscf import scf, __version__
    if __version__ != "2.15.1":
        return scf.diis.CDIIS

    class GuardedCDIIS(scf.diis.CDIIS):
        def extrapolate(self, nd=None):
            try:
                return super().extrapolate(nd)
            except np.linalg.LinAlgError as error:
                # A singular solve or a different failure must still propagate.
                n = self.get_num_vec() if nd is None else nd
                if (str(error) != "Internal Error." or not 1 <= n <= 12
                        or self._diisfile is not None or self._H is None
                        or self._H.dtype != np.float64):
                    raise
                h = self._H[:n+1,:n+1]
                if (h.shape != (n+1,n+1) or not np.isfinite(h).all()
                        or not np.array_equal(h,h.T)):
                    raise
                from scipy.linalg import eigh
                # Retry the unaltered matrix with divide and conquer. The
                # same criterion also applies to an already scaled history.
                w,v = eigh(h, driver="evd")
                norm = np.linalg.norm(h)
                if not (np.isfinite(norm) and norm > 0
                        and np.linalg.norm(h@v-v*w) <= 1.e-13*norm
                        and np.linalg.norm(v.T@v-np.eye(n+1)) <= 1.e-13):
                    raise
                out = _pulay_mix(self,h,w,v)
                if not np.isfinite(out).all():
                    raise
                lib.logger.warn(self,"Recovered CDIIS after EVR internal error using verified EVD")
                return out

    return GuardedCDIIS


@lru_cache(maxsize=2)
def _small_cdiis_type(local_eigh=False):
    """Keep PySCF's DIIS solve and history. Avoid repeated tiny BLAS dispatches."""
    import numpy as np
    from pyscf import lib, scf

    if local_eigh:
        from scipy.linalg.lapack import dsyevr
        workspace = _eigen_workspace

    class SmallCDIIS(_guarded_cdiis_type()):
        _metric = None
        _fallback = False

        def extrapolate(self, nd=None):
            # With just one error, the affine constraint fixes its
            # coefficient at exactly 1. Keep the history for later calls,
            # and never alias its Fock vector. On this bounded interval
            # both eigenvalues of [[0,1],[1,e]] are far above the cutoff
            # in magnitude. Use the ordinary solve for unusual histories.
            if (nd == 1 and not self._fallback and self._diisfile is None
                    and self._H is not None and self._H.dtype == np.float64
                    and self._H[0,0] == 0. and self._H[0,1] == self._H[1,0] == 1.
                    and 0. <= self._H[1,1] <= 1.e4):
                x = self.get_vec(0)
                if type(x) is np.ndarray and x.dtype == np.float64:
                    return x.copy()
            # Leave custom and out-of-core histories to the ordinary
            # extrapolator, including its pseudoinverse.
            if (not local_eigh or nd is None or not 1 <= nd <= 12
                    or self._H is None or self._H.dtype != np.float64
                    or self._diisfile is not None or self._fallback):
                return super().extrapolate(nd)
            h = self._H[:nd+1, :nd+1]
            if not np.isfinite(h).all():
                return super().extrapolate(nd)
            w, iw = workspace(nd+1)
            levels, vectors, count, _, info = dsyevr(h, lower=True, lwork=w, liwork=iw)
            if info or count != nd+1:
                return super().extrapolate(nd)
            # Even a rank-deficient history already has all eigenvectors.
            return _pulay_mix(self,h,levels,vectors)

        def update(self, s, d, f, *args, **kwargs):
            c = self.Corth
            if (self._fallback or self.damp or self.rollback or c is None
                    or hasattr(c, "orbsym") or s.ndim != 2 or c.ndim != 2
                    or f.shape != d.shape or f.shape not in (s.shape, (2, *s.shape))
                    or any(x.dtype != np.float64 for x in (c, s, d, f))):
                return super().update(s, d, f, *args, **kwargs)
            # The left projection is constant only within this SCF stage.
            first = self._metric is not s or self._orth is not c
            if first:
                self._metric, self._orth = s, c
                self._left = c.T @ s
            def residual(dm, field):
                sdf = self._left @ dm @ field @ c
                return (sdf.T - sdf).ravel()
            error = (residual(d, f) if f.ndim == 2 else
                     np.concatenate([residual(d[i], f[i]) for i in range(2)]))
            if first:
                # BLAS libraries can differ. Keep the original route if
                # the first actual commutator differs even in its last bit.
                ref = scf.diis.get_err_vec(s, d, f, c)
                if not np.array_equal(error, ref):
                    self._fallback = True
                error = ref
            return lib.diis.DIIS.update(self, f, xerr=error)

    return SmallCDIIS


def _pair_maps(eri,n,spin,compact=None):
    """Build J-K/2 and optionally K/2 in real symmetric AO-pair space.

    For a >= b, i >= j the symmetrized exchange coefficient before
    multiplying off-diagonal density entries by two is
    ((ai|bj) + (aj|bi))/2.  Its matrix is symmetric under ab <-> ij.
    Take one leading AO a at a time, expanding only the first (a+1)
    AOs of each index. No n**4 integer permutation or full ERI tensor.
    """
    if compact is not None:
        half_k=_triangular_exchange(eri,n,*compact)
        if spin:
            return eri-half_k,half_k
        return np.subtract(eri,half_k,out=half_k),None
    # Response calculations multiply many right-hand sides at once.
    # Maintain their dense BLAS-3 layout and existing interface.
    charge=lib.unpack_tril(eri)
    magnetic=np.empty_like(charge) if spin else None
    start=0
    for q in range(1,n+1):
        stop=start+q
        # Rows (a,i), i <= a, have not been overwritten by earlier panels.
        block=lib.unpack_tril(np.ascontiguousarray(charge[start:stop,:stop])).swapaxes(0,1)
        half_k=lib.pack_tril(np.add(block,block.swapaxes(1,2),order='C'))
        half_k*=.25
        charge[start:stop,:stop]-=half_k
        charge[:start,start:stop]=charge[start:stop,:start].T
        if spin:
            magnetic[start:stop,:stop]=half_k
            magnetic[:start,start:stop]=half_k[:,:start].T
        start=stop
    return charge,magnetic


def _pair_budget(n,spin):
    p=n*(n+1)//2
    # Keep the original s8 integrals for stability/post-HF work. Add one
    # s8 charge map, optionally a spin map and conservative panel storage.
    return 8*((2+int(spin))*p*(p+1)//2 + 4*n**3 + 12*n*n)


def _packed_hf(mf,spin):
    n=mf.mol.nao_nr()
    p=n*(n+1)//2
    required=_pair_budget(n,spin)
    missing = object()
    if (getattr_static(mf,'with_df',None) is not None or getattr_static(mf,'xc',missing) is not missing
            or not mf.istype('UHF' if spin else 'RHF') or mf.istype('ROHF')
            or required>mf.max_memory*1e6*.25):
        return None
    if mf._eri is None:
        mf._eri=mf.mol.intor('int2e',aosym='s8')
    if mf._eri.shape!=(p*(p+1)//2,) or mf._eri.dtype!=np.float64:
        return None
    return _compact_hf(mf._eri,n,spin)


def _compact_hf(eri,n,spin):
    from scipy.linalg.blas import dspmv
    i,j=np.tril_indices(n)
    p=len(i)
    weights=np.where(i==j,1.,2.)
    lookup=np.empty((n,n),dtype=np.intp)
    lookup[i,j]=lookup[j,i]=np.arange(p)
    charge,magnetic=_pair_maps(eri,n,spin,(i,j,lookup))
    # C lower triangle by rows == BLAS upper triangle by columns.
    # dspmv reads the map directly, without restoring a square matrix.
    def restricted(mol, dm, *args, **kwargs):
        return dspmv(p,1.,charge,weights*dm[i,j])[lookup]
    restricted.pair_matrix_bytes=charge.nbytes
    restricted.response_maps=(charge,None)
    if not spin:
        return restricted
    transform=_hf_native()[1] if 12<=n<=36 else None
    def apply(mol, dm, *args, **kwargs):
        # F_alpha/beta = (J-K/2)(D_alpha+D_beta) -/+ (K/2)(D_alpha-D_beta)
        if dm.ndim==2:
            shared=restricted(mol,dm)
            return np.stack((shared,shared))
        if (transform is not None and dm.shape==(2,n,n) and dm.dtype==np.float64 and
                dm.flags.c_contiguous and dm.flags.aligned):
            pair=np.empty((2,p))
            if transform(dm.ctypes.data,pair.ctypes.data,n,0)==0:
                combined=np.empty_like(pair)
                combined[0]=dspmv(p,1.,charge,pair[0])
                combined[1]=dspmv(p,1.,magnetic,pair[1])
                out=np.empty((n,n,2))
                if transform(combined.ctypes.data,out.ctypes.data,n,1)==0:
                    return out.transpose(2,0,1)
        a,b=dm[:,i,j]
        v=dspmv(p,1.,charge,weights*(a+b))
        k=dspmv(p,1.,magnetic,weights*(a-b))
        return np.stack((v-k,v+k))[:,lookup]
    apply.pair_matrix_bytes=charge.nbytes+magnetic.nbytes
    apply.response_maps=(charge,magnetic)
    apply.restricted=restricted
    return apply


class PairWorkspace:
    """One geometry, one caller at a time. Reuse ERIs across vertical states.

    Orbitals, densities, guesses and energies remain specific to each solve.
    Keep a private s8 backup. Never attach it directly to a mutable SCF object.
    """
    def __init__(self, max_bytes=64*1024**2):
        if type(max_bytes) is not int or max_bytes<=0:
            raise ValueError('Positive pair workspace byte budget required')
        self.max_bytes=max_bytes
        self.clear()

    def clear(self):
        self._key=self._eri=self._maps=None
        self._vertical=None

    def prepare(self,mf):
        from pyscf.scf import hf,uhf
        m=mf.mol
        if (type(mf) not in (hf.RHF,uhf.UHF) or type(m) is not gto.Mole
                or getattr(mf,'with_df',None) is not None or mf._eri is not None
                or 'intor' in vars(m) or any(k in vars(mf) for k in
                    ('get_j','get_k','get_jk','get_veff'))):
            self.clear()
            return None,False
        n=m.nao_nr()
        p=n*(n+1)//2
        arrays=(m._atm,m._bas,m._env)
        required=_pair_budget(n,True)+4*p*(p+1)+sum(a.nbytes for a in arrays)
        if required>min(self.max_bytes,mf.max_memory*1e6*.25):
            self.clear()
            return None,False
        key=(m.cart,tuple((a.shape,a.dtype.str,a.tobytes()) for a in arrays))
        hit=key==self._key
        if hit:
            mf._eri=self._eri.copy()
        else:
            self.clear()
            eri=m.intor('int2e',aosym='s8')
            if eri.shape!=(p*(p+1)//2,) or eri.dtype!=np.float64:
                return None,False
            self._maps=_compact_hf(eri,n,True)
            self._eri=eri.copy()
            self._key=key
            mf._eri=eri
        # S, X, h, template, seed environment and its projection are
        # reusable for a vertical series. Recheck the budget on each hit.
        if required+8*10*n*n>min(self.max_bytes,mf.max_memory*1e6*.25):
            self._vertical=None
        elif self._vertical is None:
            self._vertical={}
        return (self._maps if mf.istype('UHF') else self._maps.restricted),hit


def packed_rhf(mf):
    return _packed_hf(mf,False)


def packed_uhf(mf):
    return _packed_hf(mf,True)


def _grid_signature(mol,grids,nao,deriv,budget):
    """Include actual pruned grids, not only the requested grid level."""
    arrays=(mol._atm,mol._bas,mol._env,grids.coords,grids.weights,grids.non0tab)
    if sum(a.nbytes for a in arrays if a is not None)>budget:
        return None
    frozen=tuple(None if a is None else (a.shape,a.dtype.str,a.tobytes()) for a in arrays)
    return mol.cart,nao,deriv,grids.cutoff,frozen


def _box_order(mol, coords):
    """Stable lexicographic box order without factorizing N triples of ints."""
    from pyscf.dft import gen_grid
    xyz = mol.atom_coords()
    low = xyz.min(axis=0) - gen_grid.GROUP_BOUNDARY_PENALTY
    high = xyz.max(axis=0) + gen_grid.GROUP_BOUNDARY_PENALTY
    # Match the reference reciprocal multiplications even on a box face.
    extent = high - low
    counts = np.rint(extent * (1. / gen_grid.GROUP_BOX_SIZE))
    if not np.all((counts >= 1) & (counts <= 10000)):
        return None
    dims = counts.astype(np.intp)
    if math.prod(map(int, dims + 2)) > np.iinfo(np.intp).max:
        return None
    scaled = (coords - low) * (1. / (extent / dims))
    np.floor(scaled, out=scaled)
    np.clip(scaled, -1, dims, out=scaled)
    # Mixed-radix key including both exterior cells. Within a box the
    # original atom/radial/angular order is part of the numerical result.
    cells = scaled.astype(np.intp)
    cells += 1
    keys = np.ravel_multi_index(cells.T, dims + 2)
    return np.argsort(keys, kind='stable')


def _ordered_grid(mf):
    """Build only the default, density-independent PySCF grid, preserving object identity."""
    import sys
    from copy import copy
    from pyscf import __version__
    from pyscf.dft import rks, gen_grid
    if (sys.platform != 'win32' or __version__ != '2.15.1'
            or type(mf) is not rks.RKS
            or os.getenv('AETHER_GRID_ORDER') == 'off'):
        return False
    mol, grid = mf.mol, mf.grids
    if (type(mol) is not gto.Mole or type(grid) is not gen_grid.Grids
            or grid.mol is not mol or grid.coords is not None or grid.weights is not None
            or grid.non0tab is not None or not isinstance(grid.atom_grid, dict)
            or grid.atom_grid or grid.level not in (0, 1, 2, 3)
            or mol.natm != 2 or mf.small_rho_cutoff > 1.e-20
            or mol.symmetry or mf.max_memory < 256 or mol.atom_charges().max() > 10
            or any(k in vars(grid) for k in ('build','gen_atomic_grids','get_partition',
                                            '_select_grids','_add_padding','make_mask',
                                            'radi_method','becke_scheme','prune','radii_adjust',
                                            'atomic_radii'))
            or any(k in vars(mf) for k in ('initialize_grids','kernel'))):
        return False
    work = copy(grid)
    # Let PySCF construct the quadrature and all atom metadata. Padding
    # belongs at the end, never in the permutation of physical points.
    work.alignment = 1
    work.build(with_non0tab=False, sort_grids=False)
    order = _box_order(mol, work.coords)
    if order is None:
        return False
    work._select_grids(order)
    work.alignment = grid.alignment
    work._add_padding()
    mask = work.make_mask(mol, work.coords)
    for name in ('coords', 'weights', 'atm_idx', 'quadrature_weights'):
        setattr(grid, name, getattr(work, name))
    grid.non0tab = grid.screen_index = mask
    return True




class GridCache:
    """One SCF, one grid. Copy each AO tile before PySCF reuses its buffer."""
    def __init__(self,mf,shared=None):
        from copy import copy
        self.ni=copy(mf._numint)
        self.original=self.ni.block_loop
        self.ni.block_loop=self.blocks
        self.mf=mf
        self.hits=0
        self.size=0
        self.cache=None
        self.shared=shared
        self.signature=None
        self.received=False
        self.vwn_blocks=0
        self.numpy_vwn_blocks=0
        self.vwn_original=None
        self._enable_vwn()

    def _enable_vwn(self):
        from pyscf.dft import rks,numint,libxc
        ni=self.ni
        code=self.mf.xc
        if (type(self.mf) is not rks.RKS or self.mf.mol.spin
                or type(ni) is not numint.NumInt or ni.libxc is not libxc
                or ni.omega is not None or not isinstance(code,str)
                or code.lower() not in ('lda,vwn','lda,vwn5')
                or any(k in vars(ni) for k in ('eval_xc','eval_xc1','eval_xc_eff','_xc_type','nr_rks'))
                or code in getattr(libxc,'_CUSTOM_FUNC_R',{})
                or 'lda,vwn' in getattr(libxc,'_CUSTOM_FUNC_R',{})
                or libxc.parse_xc(code)!=((0.,0.,0.),((1,1.),(7,1.)))
                or os.environ.get('AETHER_RUST_XC','').lower() in ('0','false','off')):
            return
        self.vwn_code=code
        self.vwn_original=ni.eval_xc_eff
        ni.eval_xc_eff=self._vwn_first

    def _vwn_first(self,xc_code,rho,deriv=1,omega=None,xctype=None,verbose=None,spin=None):
        from pyscf.dft import libxc
        if (xc_code==self.vwn_code and spin==0 and deriv==1 and omega is None
                and xctype=='LDA' and isinstance(rho,np.ndarray) and rho.size>=4096
                and xc_code not in getattr(libxc,'_CUSTOM_FUNC_R',{})
                and 'lda,vwn' not in getattr(libxc,'_CUSTOM_FUNC_R',{})
                and os.environ.get('AETHER_RUST_XC','').lower() not in ('0','false','off')):
            cfg=os.environ.get('AETHER_RUST_LIBRARY'),os.environ.get('AETHER_RUST')
            native=_vwn(libxc.eval_xc,cfg)
            if native is not None:
                pair=native(rho)
                if pair is not None:
                    if getattr(native,'backend','rust')=='numpy':
                        self.numpy_vwn_blocks+=1
                    else:
                        self.vwn_blocks+=1
                    return [pair[0],pair[1][None,:],None,None]
        return self.vwn_original(xc_code,rho,deriv=deriv,omega=omega,xctype=xctype,
                                 verbose=verbose,spin=spin)

    def release(self):
        self.cache=None
        self.ni.__dict__.pop('block_loop',None)
        if self.vwn_original is not None:
            self.ni.__dict__.pop('eval_xc_eff',None)

    def donate(self):
        # A previous solver retains its mutable grids, even after convergence.
        # Only pass owned AO values and slice boundaries across solvers.
        if self.signature is None or self.cache is None:
            return
        from pyscf.dft.numint import BLKSIZE
        grids=self.mf.grids
        tiles=[]
        start=0
        for ao,mask,w,c in self.cache[1]:
            stop=start+len(w)
            if (not np.array_equal(w,grids.weights[start:stop]) or
                    not np.array_equal(c,grids.coords[start:stop])):
                return
            rows=None
            if mask is not None:
                j=start//BLKSIZE
                rows=slice(j,j+len(mask))
                if grids.non0tab is None or not np.array_equal(mask,grids.non0tab[rows]):
                    return
            tiles.append((ao,rows,slice(start,stop)))
            start=stop
        if start==len(grids.weights) and tiles:
            self.shared.update(signature=self.signature,tiles=tiles)

    def blocks(self,mol,grids,nao=None,deriv=0,max_memory=2000,non0tab=None,blksize=None,buf=None):
        def normal():
            return self.original(mol,grids,nao,deriv,max_memory,non0tab,blksize,buf)
        if (mol is not self.mf.mol or grids is not self.mf.grids or grids.coords is None or
            buf is not None or non0tab is not None or blksize is not None or deriv not in (0,1)):
            yield from normal()
            return
        key=(id(grids.coords),id(grids.weights),id(grids.non0tab),len(grids.weights),nao,deriv)
        if self.cache and self.cache[0]==key:
            self.hits+=1
            yield from self.cache[1]
            return
        size=key[3]*mol.nao_nr()*(4 if deriv else 1)*8
        budget=min(256e6,.16*self.mf.max_memory*1e6,.25*max_memory*1e6)
        if size > budget:
            if self.shared is not None:
                self.shared.clear()
            yield from normal()
            return
        self.cache=None
        self.signature=None
        if self.shared is not None and grids.mol is mol:
            # Only one completed SCF can donate tiles. PySCF independently
            # builds and prunes the next grid before this comparison.
            signature=_grid_signature(mol,grids,nao,deriv,budget-size)
            if signature is not None:
                self.signature=(type(self.ni),signature)
                if self.shared.get("signature")==self.signature:
                    self.received=True
                    self.hits+=1
                    self.size=size
                    self.cache=(key,[(ao,None if mask is None else grids.non0tab[mask],
                                      grids.weights[sl],grids.coords[sl])
                                     for ao,mask,sl in self.shared["tiles"]])
                    self.shared.clear()
                    yield from self.cache[1]
                    return
            self.shared.clear()
        tiles=[]
        for ao,mask,w,c in normal():
            tiles.append((ao.copy(order='K'),mask,w,c))
            yield ao,mask,w,c
        self.size=size
        self.cache=(key,tiles)


def grid_kernel(mf, *, cache_stats=None, shared=None, **kwargs):
    """Reuse AO values at fixed geometry, optionally across state searches' guesses.

    Drop the copied numerical integrator before gradients or response, including
    on deadline exceptions. The caller owns an otherwise ordinary PySCF solver.
    """
    original = mf._numint
    _ordered_grid(mf)
    cache = GridCache(mf,shared)
    mf._numint = cache.ni
    try:
        energy = mf.kernel(**kwargs)
        if shared is not None and mf.converged and np.isfinite(energy):
            cache.donate()
        return energy
    except BaseException:
        if shared is not None:
            shared.clear()
        raise
    finally:
        mf._numint = original
        cache.release()
        if cache_stats is not None:
            cache_stats.update(reusedGridPasses=cache.hits, cachedAOBytes=cache.size,
                               rustVwnBlocks=cache.vwn_blocks,numpyVwnBlocks=cache.numpy_vwn_blocks)


class Koopman:
    """Local affine EDMD in snapshot space. Each pair is a true SCF map
    evaluation F -> h + V[D(F)], including when F was a DIIS extrapolate.
    No extra kernel calls in the look-ahead. Never supplies a stopping test.
    """
    def __init__(self, limit):
        self.rows=[]
        self.last_input=None
        self.limit=min(limit,8)
        self.paused=0
        self.report=dict(trials=0,proposed=0,improved=0,rejected=0,resets=0,branchChanges=0,
                         verified=False,fitSeconds=0.)

    def propose(self):
        """One nonlinear observable plus Fock coordinates. Fixed point
        of the lifted affine map via Woodbury in the sample dimension.
        """
        x,y=self.rows[-1]
        delta=(y-x).ravel()
        residual=float(np.linalg.norm(delta))
        if residual<1e-14:
            return None,dict(decision='small')
        X=np.array([(u-x).ravel() for u,_ in self.rows[:-1]])
        Y=np.array([(v-y).ravel() for _,v in self.rows[:-1]])
        lengths=np.linalg.norm(X,axis=1)
        if lengths.min()<1e-14:
            return None,dict(decision='duplicate')
        # Lift of F: [F-x, alpha ||F-x||²], centered on the last input.
        # Scale the *pairs* together so distant observations do not dominate.
        alpha=.12/max(residual,float(lengths.max()))
        X/=lengths[:,None]
        Y/=lengths[:,None]
        dx=alpha*lengths
        dy=alpha*(lengths*np.einsum('ij,ij->i',Y,Y)+2*(Y@delta))
        b=alpha*residual**2
        gram=X@X.T+np.outer(dx,dx)
        cross=X@Y.T+np.outer(dx,dy)
        reg=gram+1e-9*np.eye(len(gram))
        try:
            eig=np.linalg.eigvals(np.linalg.solve(reg,cross))
            z=np.linalg.solve(reg-cross,X@delta+dx*b)
        except np.linalg.LinAlgError:
            return None,dict(decision='singular')
        # Approximate defect of the fixed point in the full lifted space.
        diff=delta+z@Y-z@X
        defect=math.hypot(float(np.linalg.norm(diff)),float(b+z@(dy-dx)))/residual
        radius=float(np.max(np.abs(eig)))
        weights=float(np.linalg.norm(z/lengths,1))
        if not math.isfinite(radius+defect+weights):
            return None,dict(decision='nonfinite')
        stats=dict(defect=defect,spectralRadius=radius,extrapolation=weights,snapshots=len(self.rows))
        if defect>.3 or radius>1.8 or weights>4:
            return None,dict(stats,decision='unreliable')
        return y+(z@Y).reshape(y.shape),dict(stats,decision='trial')

    def next(self, raw, fallback, gap, phase, shift, remaining):
        start=time.perf_counter()
        if self.last_input is not None:
            self.rows.append((self.last_input,raw.copy()))
            if len(self.rows)>self.limit:
                self.rows.pop(0)
        if self.paused:
            self.paused-=1
            info=dict(decision='cooldown')
        elif len(self.rows)<3:
            info=dict(decision='collect')
        elif remaining is not None and remaining<6:
            info=dict(decision='near-finish')
        elif shift or gap<.03 or phase=='diverging':
            info=dict(decision='gap-or-risk')
        else:
            self.report['trials']+=1
            candidate,info=self.propose()
            if candidate is not None:
                # The DIIS step is a trust scale, never a new reference value.
                step=np.linalg.norm(fallback-raw)
                distance=np.linalg.norm(candidate-fallback)
                if step<1.e-14 or distance>1.5*step:
                    info['decision']='outside-trust'
                else:
                    fallback=candidate
                    self.report['proposed']+=1
            if info['decision']!='trial':
                self.report['rejected']+=1
        self.last_input=fallback.copy()
        self.report['fitSeconds']+=time.perf_counter()-start
        return fallback,info

    def observe(self, info, norm, previous, overlap):
        if info['decision']!='trial':
            return
        ratio=norm/max(previous,1.e-30)
        info['gradientRatio']=ratio
        if overlap<.98 or ratio>1.05:
            if overlap<.98:
                self.report['branchChanges']+=1
            # Drop the model. The exact evaluation remains available to DIIS.
            info['decision']='reset'
            self.rows.clear()
            self.paused=2
            self.report['resets']+=1
        elif ratio<1:
            self.report['improved']+=1


def verify_rebuild(mf, report, tol, grad, *, _local_core=None):
    """Independent of packed pair / grid cache, model and incremental Veff."""
    dm=mf.make_rdm1()
    h=mf.get_hcore() if _local_core is None else _local_core
    v=mf.get_veff(mf.mol,dm)
    energy=float(mf.energy_tot(dm,h,v))
    gradient=float(np.linalg.norm(mf.get_grad(mf.mo_coeff,mf.mo_occ,h+v)))
    error=abs(energy-float(mf.e_tot))
    passes=bool(math.isfinite(energy+gradient) and error<tol and gradient<grad)
    report.update(verified=passes,rebuildEnergyHa=energy,rebuildGradient=gradient,rebuildErrorHa=error)
    return passes


def _hf_metric(mf,fast,vertical=None,local_overlap=None):
    """Prepare one S and one canonical orthogonalizer per ordinary HF solve."""
    from pyscf.scf import hf,uhf
    if (fast is None or type(mf) not in (hf.RHF,uhf.UHF)
            or type(mf.mol) is not gto.Mole or mf.mol.nao_nr()>128
            or not hasattr(hf.SCF,'_eigh') or type(mf)._eigh is not hf.SCF._eigh
            or not hasattr(hf,'check_linear_dependency') or not hasattr(hf,'_adjust_phase_')
            or not hasattr(hf,'overlap_zero_eigenvalue_threshold')
            or not hasattr(hf,'remove_overlap_zero_eigenvalue')
            or mf.chkfile or mf.verbose>=lib.logger.WARN or not mf.conv_check
            or not hasattr(mf,'do_gcp') or mf.do_disp() or mf.do_gcp() or mf.mol._ecp or mf.mol._pseudo
            or any(k in vars(mf) for k in ('get_ovlp','check_linear_dependency',
               'get_occ','get_fock','get_veff','get_hcore','get_grad','make_rdm1',
               '_eigh','eig','kernel','scf','pre_kernel','post_kernel','build','_finalize',
               'energy_elec','energy_tot','energy_nuc','spin_square','get_j','get_k','get_jk'))
            or 'intor' in vars(mf.mol) or 'intor_symmetric' in vars(mf.mol)):
        return None
    policy=(hf.remove_overlap_zero_eigenvalue,hf.overlap_zero_eigenvalue_threshold)
    if vertical is not None:
        if vertical.get('orthogonalization')==policy:
            return vertical['metric']
        vertical.clear()
    # PathMemory already validated S for this very same geometry.
    # Repeat the backend linear-dependency check with its own policy.
    s=mf.get_ovlp() if local_overlap is None else local_overlap
    x=mf.check_linear_dependency(s)
    if vertical is not None:
        vertical.update(orthogonalization=policy,metric=(s,x))
    return s,x


def _hf_loop(mf,initial,metric,fast,spin,fock,check,vertical=None):
    """Small packed HF path with shared occupied slices and no checkpoint I/O.

    DSYEVR already orders the roots. A stable sort of rounded eigenvalues
    preserves this order. Cross-check occupations with the backend at exit.
    Keep the backend eigensolver, initial UHF contraction and spin checks.
    """
    s,x=metric
    m=mf.mol
    na,nb=mf.nelec if spin else (m.nelectron//2,)*2
    if not 0<min(na,nb)<=max(na,nb)<x.shape[1]:
        return False
    nmo=x.shape[1]
    occ=np.zeros((2,nmo) if spin else nmo)
    if spin:
        occ[0,:na]=1
        occ[1,:nb]=1
    else:
        occ[:na]=2
    mf.build(m)
    if vertical is not None and 'hcore' in vertical:
        h=vertical['hcore']
    else:
        h=mf.get_hcore(m)
        if vertical is not None:
            vertical['hcore']=h
    dm=initial
    v=mf.get_veff(m,dm)
    energy=mf.energy_tot(dm,h,v)
    nuc=mf.scf_summary['nuc']
    final=False
    mf.cycles=0
    for step in range(mf.max_cycle+1):
        if not final:
            update=fock(h,s,v,dm,step)
            mf.cycles+=1
        else:
            update=raw
        values,c=mf.eig(update,s,x=x)
        if spin:
            a,b=c[0,:,:na],c[1,:,:nb]
            dm=np.asarray(((a*occ[0,:na]).dot(a.T),(b*occ[1,:nb]).dot(b.T)))
        else:
            a=c[:,:na]
            dm=(a*occ[:na]).dot(a.T)
        v=fast(m,dm)
        last,energy=energy,mf.energy_elec(dm,h,v)[0]+nuc
        raw=h+v
        if spin:
            ga=c[0,:,na:].T.dot(raw[0].dot(a))
            gb=c[1,:,nb:].T.dot(raw[1].dot(b))
            gradient=np.concatenate((ga.ravel(),gb.ravel()))
        else:
            gradient=c[:,na:].T.dot(raw.dot(a))*2.
        converged=check(dict(mo_coeff=c,mo_occ=occ,e_tot=energy,last_hf_e=last,
                             norm_gorb=np.linalg.norm(gradient),s1e=s,fock=raw,scf_conv=final))
        if final or (not converged and mf.cycles==mf.max_cycle):
            break
        final=converged
    if not np.array_equal(occ,mf.get_occ(values,c)):
        raise RuntimeError('Inconsistent orbital order in compact HF solver')
    mf.converged,mf.e_tot,mf.mo_energy,mf.mo_coeff,mf.mo_occ=converged,energy,values,c,occ
    return True


def _orbital_hessian(fast,coeff,occ,raw):
    """Real HF occupied/virtual residual Jacobian (half the UHF energy Hessian).

    In a moving orthonormal chart D(X)=(O+VX)(I+X'X)^-1(O+VX)'.
    The derivative of the stationarity residual is Fvv X - X Foo
    plus the two-electron response to the symmetric transition density.
    Charge and magnetization maps already contain the exchange factors.
    """
    spin = coeff.ndim==3
    n = coeff.shape[-2]
    blocks = []
    i,j=np.tril_indices(n)
    w=np.where(i==j,1.,2.)[:,None]
    for c,o,f in zip(coeff if spin else [coeff],np.atleast_2d(occ),raw if spin else [raw]):
        no=np.count_nonzero(o)
        if not 0<no<c.shape[1] or not np.all(o[:no]==(1 if spin else 2)):
            return None
        a,v=c[:,:no],c[:,no:]
        t=(v[i,:,None]*a[j,None,:]+v[j,:,None]*a[i,None,:]).reshape(len(i),-1)*w
        fmo=c.T@f@c
        g=fmo[no:,:no]
        blocks.append((a,v,t,g,fmo[:no,:no],fmo[no:,no:]))
    charge,magnetic=fast.response_maps
    t=np.hstack([b[2] for b in blocks])
    H=t.T@(lib.unpack_tril(charge)@t)
    if spin:
        t[:,blocks[0][3].size:]*=-1
        H-=t.T@(lib.unpack_tril(magnetic)@t)
        H*=.5
    start=0
    for a,v,_,g,foo,fvv in blocks:
        nv,no=g.shape
        h=H[start:start+g.size,start:start+g.size].reshape(nv,no,nv,no)
        p,q=np.arange(nv),np.arange(no)
        h[:,q,:,q]+=fvv
        h[p,:,p,:]-=foo
        start+=g.size
    return H,blocks


def _orbital_update(mf,fast,coeff,occ,raw):
    """Local HF occupied/virtual Newton step. Return only a Fock proposal."""
    spin=coeff.ndim==3
    n=coeff.shape[-2]
    size=sum(int(k.sum()*(len(k)-k.sum())) for k in np.atleast_2d(occ>0))
    if not 0<size<=96 or n>15 or 8*(6*n**4+8*size**2)>mf.max_memory*1.e6*.08:
        return None
    result=_orbital_hessian(fast,coeff,occ,raw)
    if result is None:
        return None
    H,blocks=result
    rhs=np.concatenate([b[3].ravel() for b in blocks])
    try:
        # Only follow a positive-curvature branch, without regularizing
        # a zero/negative eigenvalue into an apparent stable direction.
        from scipy.linalg import cho_factor,cho_solve
        # Reject soft directions (e.g. the occupied pi manifold of OH).
        # The margin is a test only. The linear solve uses the original H.
        if not np.isfinite(H).all():
            return None
        cho_factor(H-.002*np.eye(size),check_finite=False)
        dx=cho_solve(cho_factor(H,check_finite=False),-rhs,check_finite=False)
    except np.linalg.LinAlgError:
        return None
    if not np.linalg.norm(dx)<.01:
        return None
    start=0
    trials=[]
    for a,v,_,g,foo,fvv in blocks:
        x=dx[start:start+g.size].reshape(g.shape)
        start+=g.size
        u=a+v@x
        trials.append((u,v-a@x.T,u@np.linalg.solve(np.eye(x.shape[1])+x.T@x,u.T)-a@a.T))
    change=np.stack([d for _,_,d in trials]) if spin else 2*trials[0][2]
    candidate=raw+fast(mf.mol,change)
    residual=sum(np.linalg.norm(v.T@f@a)**2 for (a,v,_),f in
                 zip(trials,candidate if spin else [candidate]))
    if residual < .04*(rhs@rhs):
        return candidate
    return None


def _small_uhf_mode(mf,fast):
    """Lowest internal rotation of a plain UHF determinant, in the full tangent space."""
    from pyscf.scf.uhf import UHF
    if (type(mf) is not UHF or type(mf.mol) is not gto.Mole or mf.mol.symmetry
            or fast is None or not hasattr(fast,'response_maps') or mf.mol.nao>20
            or mf.mo_coeff.dtype!=np.float64 or not np.isin(mf.mo_occ,[0,1]).all()
            or mf.mol._ecp or mf.mol._pseudo or not mf.mol.spin
            or any(k in vars(mf) for k in ('stability','gen_response','get_jk','get_j','get_k',
                'get_veff','get_fock','get_occ','get_hcore','make_rdm1','energy_elec','spin_square'))):
        return None
    n=mf.mol.nao
    size=sum(no*(mf.mo_coeff.shape[-1]-no) for no in mf.nelec)
    if not 0<size<=192 or 8*(6*n**4+8*size**2)>mf.max_memory*1.e6*.08:
        return None
    result=_orbital_hessian(fast,mf.mo_coeff,mf.mo_occ,mf.get_fock())
    if result is None:
        return None
    H,blocks=result
    from scipy.linalg import eigh
    values,vectors=eigh(H+H.T,subset_by_index=(0,0))
    value=float(values[0])
    # Retain the backend decision at its classification boundary.
    if not math.isfinite(value) or abs(value+1.e-5)<5.e-6:
        return None
    return value,vectors[:,0],blocks


def _downhill_seed(mf,mode,fast):
    """Test both signs before spending one additional independent SCF start."""
    from scipy.linalg import expm
    _,vec,blocks=mode
    generators=[]
    start=0
    for a,v,_,g,*_ in blocks:
        x=np.zeros((a.shape[1]+v.shape[1],)*2)
        x[a.shape[1]:,:a.shape[1]]=vec[start:start+g.size].reshape(g.shape)
        generators.append(x-x.T)
        start+=g.size
    h=mf.get_hcore()
    def trial(transpose):
        parts=[]
        for c,u,occ in zip(mf.mo_coeff,rotations,mf.mo_occ):
            occupied=c@(u.T if transpose else u)[:,occ>0]
            parts.append(occupied@occupied.T)
        d=np.asarray(parts)
        energy=float(np.sum(d*(h+.5*fast(mf.mol,d)))+mf.energy_nuc())
        return energy,d
    # The curvature is local. A unit rotation may overshoot a shallow well.
    for step in (.5,.25,.125,.0625,.03125,.015625):
        rotations=[expm(step*x) for x in generators]
        energy,density=min((trial(False),trial(True)),key=lambda t:t[0])
        if energy<mf.e_tot:
            return energy,density
    raise ValueError('No downhill UHF rotation')


def _reuse_metric(mf):
    """Only a plain, memory-bounded, geometry-local PySCF overlap."""
    return (_plain_reference(mf) and type(mf.mol) is gto.Mole
            and not any(k in vars(mf) for k in ('get_ovlp','kernel','scf','build'))
            and not any(k in vars(mf.mol) for k in ('intor','intor_symmetric'))
            and 16*mf.mol.nao**2 <= min(16*1024**2, mf.max_memory*1.e6*.01))


def run_branch(mf, initial, seed, verify, target, fast_pairs=True, koopman=False, shared_pairs=None,
               shared_grid=None, metric_store=None, vertical=None, negative_modes=None,
               geometry_response=False, local_overlap=None):
    started=time.perf_counter()
    if target not in ('energy','response','reference'):
        raise ValueError('Unknown SCF accuracy target')
    tol=min(mf.conv_tol,dict(energy=1e-8,response=1e-10,reference=1e-12)[target])
    grad=min(mf.conv_tol_grad or 1., math.sqrt(tol), dict(energy=1e-5,response=1e-6,reference=1e-7)[target])
    mixer=Mixer(mf.diis_space)
    model=Koopman(mf.diis_space) if koopman else None
    hist=[]
    residuals=[]
    trace=[]
    old=None
    state=None
    shift=0.
    count=0
    pending={}
    original=mf.get_fock
    fields=('get_fock','check_convergence','get_veff','diis','callback','conv_tol','conv_tol_grad','chkfile','_eigh',
            'max_cycle')
    saved={k:mf.__dict__[k] for k in fields if k in mf.__dict__}
    fast=shared_pairs
    if fast_pairs and fast is None:
        fast=packed_uhf(mf) if mf.istype('UHF') else packed_rhf(mf)
    warm=(initial is not None and not verify and fast is not None and
          os.environ.get('AETHER_HF_RESPONSE','on' if geometry_response else '').lower() in ('on','1','true')
          and hasattr(fast,'response_maps') and mf.mol.nao<=15
          and isinstance(initial,np.ndarray) and initial.dtype==np.float64
          and initial.shape==((2,) if mf.istype('UHF') else ())+ (mf.mol.nao,)*2
          and (not hasattr(initial,'mo_occ') or np.all(np.isin(initial.mo_occ,[0.,1.,2.]))))
    metric=_hf_metric(mf,fast,vertical,local_overlap) if (not verify and (initial is None or warm)
            and isinstance(mf.init_guess,str) and mf.init_guess=='minao') else None
    if warm and metric is not None:
        # Restrict the shortcut to near-projectors from nearby geometries.
        # Keep arbitrary guesses, including fractional MINAO, on the driver.
        d=np.asarray(initial)
        scale=1. if d.ndim==3 else .5
        defect=d@metric[0]@d*scale-d
        if not (np.linalg.norm(defect)<.03*np.linalg.norm(d)
                and np.max(abs(d-d.swapaxes(-1,-2)))<1.e-12):
            metric=None
    # Scratch for this one compact HF call only. The one-electron
    # operator is independent of density. Never take it from a shared
    # vertical workspace for the independent final Fock rebuild.
    local_core={} if warm and metric is not None and vertical is None and not model else None
    compact_loop=False
    proposal=None
    attempts=0
    rejected=False
    refining=False
    retry_overlap=None
    keep_overlap=metric_store is not None and _reuse_metric(mf)
    def fock(h1e=None,s1e=None,vhf=None,dm=None,cycle=-1,diis=None,**kw):
        nonlocal old, shift, pending, proposal
        if cycle<0:
            return original(h1e,s1e,vhf,dm,**kw)
        raw=np.asarray(h1e+vhf)
        product=raw@dm@s1e
        e=(product-product.swapaxes(-1,-2)).ravel()
        norm=float(np.linalg.norm(e))
        angle=0. if old is None else float((e@old)/max(1e-30,norm*residuals[-1]))
        old=e
        residuals.append(norm)
        gap=trace[-1]['gapHa'] if trace else .5
        cls,predict,risk=trend(residuals,angle,gap,grad)
        if proposal is not None:
            pending=dict(phase=cls,estimatedCycles=predict,risk=risk,
                         history=0,shiftHa=0.,inputResidual=norm,errorCosine=angle,
                         orbitalNewton=True)
            update,proposal=proposal,None
            mixer.rows.clear()
            shift=0.
            return update
        update,depth=mixer.update(raw,e,cls)
        danger=dict(oscillating=.14,diverging=.32,stalled=.0).get(cls,0.)
        gate=min(1.,residuals[-1]/.008)
        desired=(max(0.,.09-gap)*1.3+danger)*gate if cycle else 0.
        shift=min(.6,.32*shift+.68*desired) if gate>.02 else 0.
        if gap>.18 and cls!='diverging':
            shift=0.
        if shift:
            update=update+shift*(s1e-s1e@(dm*(.5 if raw.ndim==2 else 1.))@s1e)
        pending=dict(phase=cls,estimatedCycles=predict,risk=risk,history=depth,shiftHa=shift,
                     inputResidual=residuals[-1],errorCosine=angle)
        if model:
            update,pending['koopman']=model.next(raw,update,gap,cls,shift,predict)
        return update

    def check(env):
        nonlocal state, count, proposal, attempts, rejected
        count+=1
        coeff,occ=env['mo_coeff'],env['mo_occ']
        occupied_set=occupied(coeff,occ)
        mo=np.asarray(coeff).reshape(-1,*coeff.shape[-2:])
        diag=np.sum(mo*(np.asarray(env['fock'])@mo),axis=-2)
        gaps=[np.min(e[o==0])-np.max(e[o>0]) for e,o in zip(diag,np.asarray(occ).reshape(diag.shape))
              if (o==0).any() and (o>0).any()]
        energy=float(env['e_tot'])
        delta=float(energy-env['last_hf_e'])
        norm=float(env['norm_gorb'])
        overlap=match(state,occupied_set,env['s1e']) if state else None
        state=occupied_set
        final=bool(env.get('scf_conv',False))
        if final and keep_overlap:
            # The final SCF check already supplied the AO metric. Use this
            # same matrix for occupation and electron-count checks.
            metric_store[id(mf)]=env['s1e']
        record=dict(pending,iteration=count,energyHa=energy,gradient=norm,changeHa=delta,
                    overlap=overlap,gapHa=float(min(gaps,default=0.)),verification=final)
        if final:
            record.update(shiftHa=0.,history=0,phase='unshifted')
            record.pop('koopman',None)
            record.pop('orbitalNewton',None)
        elif model and trace:
            model.observe(record['koopman'],norm,trace[-1]['gradient'],overlap)
        trace.append(record)
        del trace[:-200]
        hist.append(energy)
        if not np.isfinite(energy+norm+delta):
            raise RuntimeError('SCF returned a nonfinite residual')
        # A second pass starts its final check from a tighter mixed iterate.
        reached=_reached(delta,norm,tol,grad*.25 if refining and not final else grad)
        if (warm and metric is not None and not final and not reached and not refining and not rejected
                and attempts<3 and count+1<mf.max_cycle and grad<norm<.002
                and record['gapHa']>.01 and (overlap is None or overlap>.999)):
            attempts+=1
            proposal=_orbital_update(mf,fast,coeff,occ,np.asarray(env['fock']))
            rejected=proposal is None
        return reached
    grid=GridCache(mf,shared_grid) if getattr_static(mf,'_numint',None) is not None else None
    if grid:
        _ordered_grid(mf)
        original_ni=mf._numint
        mf._numint=grid.ni
    try:
        mf.diis=False
        mf.get_fock=fock
        mf.check_convergence=check
        mf.conv_tol=tol
        mf.conv_tol_grad=grad
        mf.callback=None
        from pyscf.scf import hf,uhf
        if (type(mf) in (hf.RHF,uhf.UHF) and '_eigh' not in saved and hasattr(hf.SCF,'_eigh')
                and hasattr(hf,'_adjust_phase_') and type(mf)._eigh is hf.SCF._eigh):
            mf._eigh=_real_eigh(mf._eigh)
        if fast is not None:
            if mf.istype('UHF'):
                # The first diagonalization can break an exact degeneracy
                # (e.g. the singly occupied pi orbital of NO). Retain the
                # backend's summation order for that state-defining step.
                original_veff=mf.get_veff
                def seed_veff(*args,**kwargs):
                    v=original_veff(*args,**kwargs)
                    mf.get_veff=fast
                    return v
                mf.get_veff=seed_veff
            else:
                mf.get_veff=fast
        if initial is None and isinstance(mf.init_guess,str) and mf.init_guess=='minao':
            initial=_indexed_minao(mf,metric,vertical)
        if metric is not None and initial is not None:
            compact_loop=_hf_loop(mf,initial,metric,fast,mf.istype('UHF'),fock,check,
                                  local_core if local_core is not None else vertical)
        if not compact_loop:
            mf.kernel(dm0=initial)
        elif metric_store is not None:
            metric_store[id(mf)]=metric[0]
        # A DIIS iterate can satisfy both bounds and fail the subsequent
        # unshifted diagonalization. Continue once from that density, keeping
        # the same state and mixer. Reserve a cycle for the final check.
        if (not mf.converged and trace and trace[-1]['verification']
                and trace[-1]['overlap'] is not None and trace[-1]['overlap']>=.99
                and count+1<mf.max_cycle):
            refining=True
            previous_state=state
            previous_cycles=mf.cycles
            mf.max_cycle-=count+1
            mf.kernel(dm0=mf.make_rdm1())
            mf.cycles+=previous_cycles
            retry_overlap=match(previous_state,state,mf.get_ovlp())
            if not retry_overlap>=.99:
                mf.converged=False
        if (grid and shared_grid is not None and not grid.received and
                mf.converged and np.isfinite(mf.e_tot)):
            grid.donate()
    finally:
        if grid:
            mf._numint=original_ni
            grid.release()
        for key in fields:
            if key in saved:
                setattr(mf,key,saved[key])
            else:
                mf.__dict__.pop(key,None)
    converged=bool(mf.converged and trace and trace[-1]['verification'])
    warnings=[]
    if refining and not retry_overlap>=.99:
        warnings.append('occupation-change')
    if model and model.report['branchChanges']:
        warnings.append('branch-change')
    if model and converged:
        converged=verify_rebuild(mf,model.report,tol,grad)
        if not converged:
            warnings.append('rebuild-failed')
    rebuilt={}
    if converged and attempts and any(t.get('orbitalNewton') for t in trace):
        h=local_core.get('hcore') if compact_loop and not refining and local_core else None
        converged=verify_rebuild(mf,rebuilt,tol,grad,_local_core=h)
        rebuilt['reusedLocalCore']=h is not None
        if not converged:
            warnings.append('rebuild-failed')
    if not converged:
        mf.converged=False
    internal=external=spin=None
    mode=None
    if not converged:
        warnings.append('unconverged')
    else:
        if trace[-1]['gapHa']<1e-5:
            warnings.append('near-degeneracy')
        if trace[-1]['overlap'] is not None and trace[-1]['overlap']<.99:
            warnings.append('occupation-change')
        if len(state)==2:
            # The occupied-space check has already used this branch's
            # final metric. Do not rebuild it just to test spin.
            spin_s = metric[0] if compact_loop else None
            if (spin_s is None and keep_overlap and 'spin_square' not in vars(mf)
                    and 'get_ovlp' not in vars(mf)):
                spin_s = metric_store.get(id(mf))
            spin=float((mf.spin_square(s=spin_s) if spin_s is not None else mf.spin_square())[0])
            ideal=mf.mol.spin/2
            if abs(spin-ideal*(ideal+1))>.1:
                warnings.append('spin-contamination')
        if verify:
            both=not hasattr(mf,'xc') and len(state)==1
            try:
                if not model and not both:
                    mode=_small_uhf_mode(mf,fast)
                if mode is None:
                    _,_,i,e=mf.stability(internal=True,external=both,return_status=True)
                else:
                    i,e=mode[0]>=-1.e-5,None
                    if not i and negative_modes is not None:
                        negative_modes[id(mf)]=mode
                internal=bool(i) if i is not None else None
                external=bool(e) if both and e is not None else None
                if internal is None or (both and external is None):
                    warnings.append('stability-unknown')
                if internal is False or external is False:
                    warnings.append('unstable')
            except (ValueError,RuntimeError,IndexError,NotImplementedError,AssertionError,np.linalg.LinAlgError):
                warnings.append('stability-unknown')
    data=dict(format='aether.scf.v1',converged=converged,seed=seed,cycles=count,energyHa=float(mf.e_tot),
              target=target,energyToleranceHa=tol,gradientTolerance=grad,trace=trace,spinSquare=spin,
              internalStable=internal,externalStable=external,warnings=warnings,packedPairs=fast is not None,
              pairMatrixBytes=getattr(fast,'pair_matrix_bytes',0),compactHFLoop=compact_loop,
              receivedGrid=bool(grid and grid.received),
              reusedGridPasses=grid.hits if grid else 0,gridBytes=grid.size if grid else 0,
              rustVwnBlocks=grid.vwn_blocks if grid else 0,
              numpyVwnBlocks=grid.numpy_vwn_blocks if grid else 0,
              seconds=time.perf_counter()-started)
    if refining:
        data['verificationRetryOverlap']=retry_overlap
    if mode is not None:
        data['lowestInternalCurvatureHa']=mode[0]
    if model:
        data['koopman']=model.report
    if attempts:
        data['orbitalResponse']=dict(attempts=attempts,**rebuilt)
    return mf,hist,data

def _reuse_search_eri(first, second):
    """Hand the next start only the ordinary in-core s8 tensor at this geometry."""
    eri=first._eri
    if not first.converged or second._eri is not None or not isinstance(eri,np.ndarray):
        return False
    a,b=first.mol,second.mol
    n=b.nao_nr()
    p=n*(n+1)//2
    if (eri.dtype!=np.float64 or eri.shape!=(p*(p+1)//2,) or not eri.flags.c_contiguous
            or a.cart!=b.cart or any(not np.array_equal(getattr(a,k),getattr(b,k))
                                     for k in ('_atm','_bas','_env'))):
        return False
    # Do not force the in-core path on direct-SCF systems. Leave room for
    # PySCF's alternate guess, XC and stability workspace on the second start.
    if not b.incore_anyway and (eri.nbytes>second.max_memory*1e6*.25 or not second._is_mem_enough()):
        return False
    second._eri=eri
    return True


def solve(mf, initial=None, *, mode='auto', target='energy', cores=1, memory=None, fast_pairs=True,
          serial_reuse=False, pair_workspace=None):
    """Run a bounded search. Only the selected trajectory is learned.

    serial_reuse opts in to sharing matching ERI and AO tables between
    sequential starts. Saving a build does not always save elapsed time.
    """
    if mode not in ('auto','verify','search','koopman') or type(cores)!=int or cores<1:
        raise ValueError('Check SCF strategy and cores')
    if not (mf.istype('RHF') or mf.istype('UHF')) or mf.istype('ROHF') or mf.mol.symmetry:
        raise ValueError('Use C1 real RHF, UHF, RKS or UKS')
    if mf.level_shift or mf.damp or mf.max_cycle<1:
        raise ValueError('Aether controls level shifting and damping. Clear manual overrides.')
    if mf.mol.nao_nr()<max(mf.mol.nelec) or not mf.mol.nelectron:
        raise ValueError('Invalid electron count')
    started=time.perf_counter()
    source=mf.init_guess if initial is None else 'provided'
    trial={}
    if memory is not None:
        if (type(memory) is PathMemory and (not mf.istype('UHF') or memory.geometry_response)
                and _reuse_metric(mf)
                and 'guess' not in vars(memory) and 'commit' not in vars(memory)):
            predicted,label=memory.guess(mf,_trial=trial)
        else:
            predicted,label=memory.guess(mf)
        if predicted is not None and not mf.istype('UHF') and (initial is None or label=='ridge'):
            initial,source=predicted,label
    geometry_response=(mode=='auto' and target=='response' and type(memory) is PathMemory
                       and memory.geometry_response and memory.last is not None
                       and mf.mol.spin==1 and not mf.mol.charge
                       and mf.istype('UHF') and _reuse_metric(mf) and mf.mol.nao<=15)
    branches=[(mf,initial,source)]
    if mode=='search':
        if mf.max_memory<512:
            raise ValueError('Two independent initial states require at least 512 MiB')
        import copy
        # Each branch owns its molecule, grid, checkpoint and SCF history.
        alt=copy.deepcopy(mf)
        alt.chkfile=None
        # PySCF omits direct-SCF optimizer handles from its pickle. Its
        # alternate branch still needs an empty optimizer table for direct J/K.
        if isinstance(getattr(mf,'_opt',None),dict) and getattr(alt,'_opt',None) is None:
            alt._opt={None:None}
        alt.init_guess='hcore' if source!='hcore' else 'minao'
        branches.append((alt,None,alt.init_guess))
    workers=min(cores,len(branches))
    budget=mf.max_memory
    shared=None
    reused=False
    if fast_pairs and pair_workspace is not None:
        shared,reused=pair_workspace.prepare(mf)
    if fast_pairs and len(branches)>1:
        # Exactly one geometry, model and basis. Share immutable integral
        # data only. Keep both electronic state searches independent.
        if shared is None:
            shared=packed_uhf(mf) if mf.istype('UHF') else packed_rhf(mf)
        if shared is not None:
            alt._eri=mf._eri
    serial=False
    if serial_reuse and workers==1 and len(branches)>1 and shared is None:
        serial=(_plain_reference(mf)
                and type(mf.mol) is gto.Mole and mf._eri is None
                and not any(k in mf.__dict__ for k in ('get_jk','get_veff','get_j','get_k'))
                and 'intor' not in mf.mol.__dict__ and getattr_static(mf,'with_df',None) is None)
    shared_grid={} if serial and getattr_static(mf,'_numint',None) is not None else None
    shared_eri=False
    metrics={}
    negative_modes={} if mode=='search' and shared is not None and initial is None else None
    # No third-party prediction hooks, search starts, shared vertical
    # states or cross-geometry reuse. Only the built-in compact HF loop
    # can consume this array; the regular driver computes its own S.
    local_overlap=None
    if (trial and mode=='auto' and pair_workspace is None
            and memory.maps is memory._base_maps
            and 'guess' not in vars(memory.history)):
        local_overlap=trial['overlap']
    def execute(entry):
        nonlocal shared_eri
        sc,dm,name=entry
        sc.max_memory=budget/len(branches)
        if workers>1:
            lib.num_threads(max(1,cores//workers))
        if serial and sc is not mf:
            shared_eri=_reuse_search_eri(mf,sc)
        vertical=pair_workspace._vertical if (type(pair_workspace) is PairWorkspace
                    and shared is not None and mode=='auto') else None
        return run_branch(sc,dm,name,mode!='auto',target,fast_pairs,mode=='koopman',
                          shared,shared_grid,metrics,vertical,negative_modes,
                          geometry_response=geometry_response,local_overlap=local_overlap)
    if workers>1:
        previous_threads = lib.num_threads()
        try:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                results=list(pool.map(execute,branches))
        finally:
            # Restore the caller, not the budget for this particular search.
            # Otherwise a subsequent single-thread job can run multithreaded.
            lib.num_threads(previous_threads)
    else:
        results=list(map(execute,branches))
    # Prefer a stationary, stable solution before comparing energies.
    chosen=min(results,key=lambda r:(not r[2]['converged'],bool(r[2]['warnings']),r[2]['energyHa']))
    recovery=None
    if (negative_modes and id(chosen[0]) in negative_modes
            and all(not r['converged'] or r['internalStable'] is False for _,_,r in results)):
        # An unstable UHF determinant is not a certified ground state. Keep
        # the original solution when the downhill state fails the spin check.
        parent=chosen[0]
        direction=negative_modes[id(parent)]
        recovery=dict(parent=chosen[2]['seed'],selected=False)
        try:
            energy,dm=_downhill_seed(parent,direction,shared)
            if not math.isfinite(energy):
                raise ValueError('Nonfinite trial energy')
            recovery['trialEnergyHa']=energy
            trial=parent.copy()
            trial.chkfile=None
            trial.scf_summary={}
            trial._opt={None:None}
            trial.mo_coeff=trial.mo_occ=trial.mo_energy=None
            trial.converged=False
            trial.e_tot=0.
            candidate=run_branch(trial,dm,'negative-curvature',True,target,shared_pairs=shared)
            row=candidate[2]
            results.append(candidate)
            if row['converged']:
                verify_rebuild(trial,recovery,row['energyToleranceHa'],row['gradientTolerance'])
            if (recovery.get('verified') and row['internalStable'] is True and not row['warnings']
                    and row['energyHa']<chosen[2]['energyHa']-row['energyToleranceHa']):
                chosen=candidate
                recovery['selected']=True
        except (ValueError,RuntimeError,IndexError,NotImplementedError,AssertionError,np.linalg.LinAlgError):
            recovery['failed']=True
    solved,history,report=chosen
    solved.max_memory=budget
    if recovery is not None:
        report['instabilitySearch']=recovery
    competing=False
    report.update(mode=mode,workers=workers,branches=[],sharedPairs=shared is not None and len(branches)>1,
                  reusedPairWorkspace=reused,
                  reusedSearchERI=shared_eri,reusedSearchGrid=any(row[2]['receivedGrid'] for row in results))
    for sc,_,row in results:
        item={key:row[key] for key in ('seed','energyHa','cycles','seconds','converged','internalStable','externalStable','spinSquare')}
        item['warnings']=list(row['warnings'])
        if 'lowestInternalCurvatureHa' in row:
            item['lowestInternalCurvatureHa']=row['lowestInternalCurvatureHa']
        if sc.converged and solved.converged:
            overlap=metrics[id(sc)] if id(sc) in metrics else sc.get_ovlp()
            item['overlap']=match(occupied(sc.mo_coeff,sc.mo_occ),occupied(solved.mo_coeff,solved.mo_occ),overlap)
            if item['overlap'] < .98 or abs(row['energyHa']-report['energyHa'])>max(1e-7,20*report['energyToleranceHa']):
                competing=True
        report['branches'].append(item)
    if competing:
        report['warnings'].append('competing-solutions')
    if memory is not None:
        overlap=metrics.get(id(solved))
        if (trial and solved is mf and overlap is not None
                and overlap.dtype == trial['overlap'].dtype == np.float64
                and np.array_equal(overlap.view(np.uint64),trial['overlap'].view(np.uint64))):
            memory.commit(solved,report,_root=trial['root'])
        else:
            memory.commit(solved,report)
    if solved.converged:
        overlap=metrics[id(solved)] if id(solved) in metrics else solved.get_ovlp()
        if abs(float(np.sum(np.einsum('...ij,ji->...',solved.make_rdm1(),overlap)))-solved.mol.nelectron)>1.e-6:
            raise RuntimeError('Density trace failed to conserve electrons')
    report['state']='review' if report['warnings'] else ('unchecked' if mode=='auto' else 'tested')
    report['wallSeconds']=time.perf_counter()-started
    return solved,history,report


@contextlib.contextmanager
def _track_initial_pair(mf):
    """Follow an isolated twofold-degenerate initial UKS frontier pair."""
    from pyscf.dft.uks import UKS
    if type(mf) is not UKS or not mf.mol.spin or 'get_occ' in vars(mf) or mf.mo_coeff is not None:
        raise ValueError('Use a fresh, unmodified open-shell PySCF UKS solver')
    select = mf.get_occ
    s = mf.get_ovlp()
    pairs, previous = {}, {}
    log = dict(pairs=[], tracked=0)
    calls = 0

    def occupy(e, c):
        nonlocal calls
        occupations = select(e, c)
        for i, (ei, ci, oi) in enumerate(zip(e, c, occupations)):
            p = mf.nelec[i]
            if not 0 < p < len(oi) or oi[p-1] != 1 or oi[p] != 0:
                continue
            if calls == 0:
                # No rotation unless the pair is isolated and equal to roundoff.
                tol = 128*np.finfo(float).eps*max(1., float(np.max(abs(ei))))
                if (abs(ei[p]-ei[p-1]) > tol
                        or (p > 1 and ei[p-1]-ei[p-2] <= tol)
                        or (p+1 < len(ei) and ei[p+1]-ei[p] <= tol)):
                    continue
                if np.iscomplexobj(ci):
                    raise ValueError("Pair tracking needs real orbitals")
                pair = ci[:, p-1:p+1]
                projections = s @ pair
                weights = np.linalg.norm(projections, axis=1)/np.sqrt(s.diagonal())
                best = int(np.flatnonzero(weights >= weights.max()*(1.-1e-12))[0])
                cos, sin = projections[best]/np.linalg.norm(projections[best])
                pair[:] = pair @ np.array([[cos, -sin], [sin, cos]])
                pairs[i] = p
                log['pairs'].append(dict(spin=i, frontier=p, pivotAO=best,
                                         initialGapHa=float(ei[p]-ei[p-1])))
            elif pairs.get(i) == p and abs(ei[p]-ei[p-1]) < .005:
                # Preserve the old subspace only when occupations flip cleanly.
                proj = previous[i] @ ci[:, p-1:p+1]
                first, second = np.sum(proj**2, axis=0)
                if first < .02 and second > .98:
                    oi[p-1], oi[p] = 0., 1.
                    log['tracked'] += 1
            if i in pairs:
                previous[i] = ci[:, oi > 0].T @ s
        calls += 1
        return occupations

    mf.get_occ = occupy
    try:
        yield log
    finally:
        del mf.get_occ


def solve_tracked_pair(mf, *, target='reference', cores=1):
    """Opt-in UKS state following when an initial frontier doublet swaps.

    Preserve integer occupations, rebuild the final potential and gradient
    without the SCF workspace, and return the same tuple as solve(). This is a
    stationary determinant search. It cannot identify the ground state.
    """
    started=time.perf_counter()
    with _track_initial_pair(mf) as info:
        solved,history,report=solve(mf,target=target,cores=cores)
    report['orbitalTracking']=info
    report['mode']='track-initial-pair'
    if report['converged']:
        info['rebuild']={}
        if not verify_rebuild(solved,info['rebuild'],report['energyToleranceHa'],report['gradientTolerance']):
            solved.converged=report['converged']=False
            report['warnings'].append('rebuild-failed')
        if report['trace'][-1]['gapHa']<0:
            report['warnings'].append('non-aufbau')
    if info['tracked']:
        report['warnings'].append('state-following')
    branch=report['branches'][0]
    branch.update(warnings=list(report['warnings']),converged=report['converged'])
    report['state']='review' if report['warnings'] else 'unchecked'
    report['wallSeconds']=time.perf_counter()-started
    return solved,history,report

