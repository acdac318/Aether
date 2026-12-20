"""Aether SCF. Real molecular RHF/UHF and RKS/UKS orbital updates.

The backend supplies integrals, XC and the unshifted final eigenproblem.
Imported by path in the isolated local worker and Python kit.
"""
from concurrent.futures import ThreadPoolExecutor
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


def _indexed_minao(mf,metric=None,vertical=None):
    """Build the same all-electron MINAO density from indexed atomic records.

    Map the table once per initial guess. Only atomic data are memoized.
    Reproject at the actual geometry and current AO basis every time. Leave
    custom guess providers, external basis aliases, ECP and ghosts to PySCF.
    """
    from pyscf import scf,dft
    from pyscf.scf import addons
    mol=mf.mol
    if (type(mol) is not gto.Mole or not mol.natm or mol._ecp or mol._pseudo
            or type(mf) not in (scf.hf.RHF,scf.uhf.UHF,dft.rks.RKS,dft.uks.UKS)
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
        self.history=api['History']('ridge')
        self.maps=api['overlap_maps']
        self.last=None
        self.signature=None

    def guess(self, mf):
        m=mf.mol
        tag=(tuple(m.atom_charges()),m.charge,m.spin,repr(m._basis),repr(m._ecp),m.cart,
             type(mf).__name__,getattr(mf,'xc',None),getattr(getattr(mf,'grids',None),'level',None))
        if tag!=self.signature:
            self.last=None
            self.history.entries.clear()
            self.signature=tag
        _,inv=self.maps(mf.get_ovlp())
        return self.history.guess(m.atom_coords(unit='Angstrom'),inv)

    def commit(self, mf, result):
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
            root,_=self.maps(mf.get_ovlp())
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
    if (getattr(mf,'with_df',None) is not None or hasattr(mf,'xc')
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
                               rustVwnBlocks=cache.vwn_blocks)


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


def verify_rebuild(mf, report, tol, grad):
    """Independent of packed pair / grid cache, model and incremental Veff."""
    dm=mf.make_rdm1()
    h=mf.get_hcore()
    v=mf.get_veff(mf.mol,dm)
    energy=float(mf.energy_tot(dm,h,v))
    gradient=float(np.linalg.norm(mf.get_grad(mf.mo_coeff,mf.mo_occ,h+v)))
    error=abs(energy-float(mf.e_tot))
    passes=bool(math.isfinite(energy+gradient) and error<tol and gradient<grad)
    report.update(verified=passes,rebuildEnergyHa=energy,rebuildGradient=gradient,rebuildErrorHa=error)
    return passes


def _hf_metric(mf,fast,vertical=None):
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
    s=mf.get_ovlp()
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


def run_branch(mf, initial, seed, verify, target, fast_pairs=True, koopman=False, shared_pairs=None,
               shared_grid=None, metric_store=None, vertical=None):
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
    metric=_hf_metric(mf,fast,vertical) if (not verify and initial is None
            and isinstance(mf.init_guess,str) and mf.init_guess=='minao') else None
    compact_loop=False
    refining=False
    retry_overlap=None
    def fock(h1e=None,s1e=None,vhf=None,dm=None,cycle=-1,diis=None,**kw):
        nonlocal old, shift, pending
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
        nonlocal state, count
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
        record=dict(pending,iteration=count,energyHa=energy,gradient=norm,changeHa=delta,
                    overlap=overlap,gapHa=float(min(gaps,default=0.)),verification=final)
        if final:
            record.update(shiftHa=0.,history=0,phase='unshifted')
            record.pop('koopman',None)
        elif model and trace:
            model.observe(record['koopman'],norm,trace[-1]['gradient'],overlap)
        trace.append(record)
        del trace[:-200]
        hist.append(energy)
        if not np.isfinite(energy+norm+delta):
            raise RuntimeError('SCF returned a nonfinite residual')
        # A second pass starts its final check from a tighter mixed iterate.
        return _reached(delta,norm,tol,grad*.25 if refining and not final else grad)
    grid=GridCache(mf,shared_grid) if hasattr(mf,'_numint') else None
    if grid:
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
            compact_loop=_hf_loop(mf,initial,metric,fast,mf.istype('UHF'),fock,check,vertical)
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
    if not converged:
        mf.converged=False
    internal=external=spin=None
    if not converged:
        warnings.append('unconverged')
    else:
        if trace[-1]['gapHa']<1e-5:
            warnings.append('near-degeneracy')
        if trace[-1]['overlap'] is not None and trace[-1]['overlap']<.99:
            warnings.append('occupation-change')
        if len(state)==2:
            spin=float((mf.spin_square(s=metric[0]) if compact_loop else mf.spin_square())[0])
            ideal=mf.mol.spin/2
            if abs(spin-ideal*(ideal+1))>.1:
                warnings.append('spin-contamination')
        if verify:
            both=not hasattr(mf,'xc') and len(state)==1
            try:
                _,_,i,e=mf.stability(internal=True,external=both,return_status=True)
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
              seconds=time.perf_counter()-started)
    if refining:
        data['verificationRetryOverlap']=retry_overlap
    if model:
        data['koopman']=model.report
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
    if memory is not None:
        predicted,label=memory.guess(mf)
        if predicted is not None and not mf.istype('UHF') and (initial is None or label=='ridge'):
            initial,source=predicted,label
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
        from pyscf import scf,dft
        serial=(type(mf) in (scf.hf.RHF,scf.uhf.UHF,dft.rks.RKS,dft.uks.UKS)
                and type(mf.mol) is gto.Mole and mf._eri is None
                and not any(k in mf.__dict__ for k in ('get_jk','get_veff','get_j','get_k'))
                and 'intor' not in mf.mol.__dict__ and getattr(mf,'with_df',None) is None)
    shared_grid={} if serial and hasattr(mf,'_numint') else None
    shared_eri=False
    metrics={}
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
                          shared,shared_grid,metrics,vertical)
    if workers>1:
        try:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                results=list(pool.map(execute,branches))
        finally:
            lib.num_threads(cores)
    else:
        results=list(map(execute,branches))
    # Prefer a stationary, stable solution before comparing energies.
    chosen=min(results,key=lambda r:(not r[2]['converged'],bool(r[2]['warnings']),r[2]['energyHa']))
    solved,history,report=chosen
    solved.max_memory=budget
    report.update(mode=mode,workers=workers,branches=[],sharedPairs=shared is not None and len(branches)>1,
                  reusedPairWorkspace=reused,
                  reusedSearchERI=shared_eri,reusedSearchGrid=any(row[2]['receivedGrid'] for row in results))
    for sc,_,row in results:
        item={key:row[key] for key in ('seed','energyHa','cycles','seconds','converged','internalStable','externalStable','spinSquare')}
        item['warnings']=list(row['warnings'])
        if sc.converged and solved.converged:
            overlap=metrics[id(sc)] if id(sc) in metrics else sc.get_ovlp()
            item['overlap']=match(occupied(sc.mo_coeff,sc.mo_occ),occupied(solved.mo_coeff,solved.mo_occ),overlap)
            if item['overlap'] < .98 or abs(row['energyHa']-report['energyHa'])>max(1e-7,20*report['energyToleranceHa']):
                report['warnings'].append('competing-solutions')
        report['branches'].append(item)
    if memory is not None:
        memory.commit(solved,report)
    if solved.converged:
        overlap=metrics[id(solved)] if id(solved) in metrics else solved.get_ovlp()
        if abs(float(np.sum(np.einsum('...ij,ji->...',solved.make_rdm1(),overlap)))-solved.mol.nelectron)>1.e-6:
            raise RuntimeError('Density trace failed to conserve electrons')
    report['state']='review' if report['warnings'] else ('unchecked' if mode=='auto' else 'tested')
    report['wallSeconds']=time.perf_counter()-started
    return solved,history,report

