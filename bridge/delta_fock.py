"""Experimental differential RHF Fock builds for a fixed AO basis and geometry."""
import math
import time

import numpy as np
from pyscf import ao2mo, scf


class DeltaFock:
    """Track *represented* density so every omitted difference remains payable.

    update(dm) returns hcore + J(dm) - K(dm)/2. Use finish(dm) before accepting
    any solution. No SCF convergence criterion is implied by a Fock budget.
    """
    def __init__(self, mf, *, atol=1e-10, rebuild=64, budget_mb=None):
        start=time.perf_counter()
        if type(mf) is not scf.hf.RHF or mf.mol.symmetry or mf.mol.spin:
            raise ValueError('Use ordinary closed-shell C1 RHF with real AOs')
        if not math.isfinite(atol) or atol<0 or type(rebuild)!=int or rebuild<1:
            raise ValueError('Check Fock tolerance and rebuild period')
        mol=mf.mol.copy()
        n=mol.nao_nr()
        p=n*(n+1)//2
        # Two fourfold arrays, extra space for independent ERI contraction,
        # hcore/indices, and the blockwise exchange permutation.
        self.bytes=8*(3*p*p+(min(32,p)*8+64)*p)
        allowance=mf.max_memory*.5 if budget_mb is None else min(float(budget_mb),mf.max_memory)
        if not math.isfinite(allowance) or self.bytes>allowance*1.e6:
            raise MemoryError(f'Differential Fock needs approx. {math.ceil(self.bytes/1.e6)} MB')
        self.atol=float(atol)
        self.rebuild=rebuild
        self.h=np.asarray(mf.get_hcore()).copy()
        if self.h.shape!=(n,n) or np.iscomplexobj(self.h) or not np.isfinite(self.h).all():
            raise ValueError('A finite real core Hamiltonian is required')
        i,j=self.i,self.j=np.tril_indices(n)
        self.index=np.empty((n,n),dtype=np.intp)
        self.index[i,j]=self.index[j,i]=np.arange(p)
        # One row per density coefficient. Keep unpermuted eightfold ERIs
        # for independent direct J and K contractions with PySCF.
        self.eri=mol.intor('int2e',aosym='s8')
        eri=ao2mo.restore(4,self.eri,n)
        self.kernel=np.empty_like(eri)
        for start_row in range(0,p,32):
            sl=slice(start_row,start_row+32)
            u,v=i[sl,None],j[sl,None]
            exchange=eri[self.index[u,i],self.index[v,j]]
            exchange+=eri[self.index[u,j],self.index[v,i]]
            self.kernel[sl]=(eri[sl]-.25*exchange)*np.where(u==v,1.,2.)
        self.maxima=np.maximum(self.kernel.max(1),-self.kernel.min(1))
        if not np.isfinite(self.maxima).all():
            raise ValueError('Nonfinite ERIs')
        self.base=None
        self.age=0
        self.disabled=False
        self.log=dict(full=0,delta=0,skip=0,fresh=0,checks=0,failures=0,appliedPairs=0,
                      initSeconds=time.perf_counter()-start)
        self.last={}

    @staticmethod
    def _gamma(n):
        t=(2*n+6)*np.finfo(float).eps
        return t/(1.-t)

    def update(self, dm, *, final=False):
        a=np.asarray(dm)
        if a.shape!=self.h.shape or np.iscomplexobj(a) or not np.isfinite(a).all():
            raise ValueError('A real finite density matrix in the same basis is required')
        a=np.asarray(a,dtype=np.float64)
        if np.max(np.abs(a-a.T))>1.e-12:
            raise ValueError('Density must be symmetric')
        d=(a[self.i,self.j]+a[self.j,self.i])*.5
        p=len(d)
        # Recompute the unrepresented difference against the current request.
        # Row maximum times |delta| bounds every omitted output component.
        action='full'
        skipped=0.
        if self.base is not None and not self.disabled and self.atol>self.rounding:
            diff=d-self.base
            cost=np.abs(diff)*self.maxima
            total=float(cost.sum())
            budget=self.atol-self.rounding-self._gamma(p)*total
            if budget>=0:
                if total<=budget:
                    action='skip'
                    skipped=total*(1+self._gamma(p))
                elif np.count_nonzero(cost>budget)<p*.15:
                    # Reallocate unused budget once, without an O(p log p) sort.
                    idx=np.flatnonzero(diff)
                    if len(idx)>=p*.15:
                        use=cost>budget/p
                        unspent=budget-float(cost[~use].sum())
                        use&=cost>unspent/max(1,np.count_nonzero(use))
                        idx=np.flatnonzero(use)
                        skipped=float(cost[~use].sum())*(1+self._gamma(p))
                    rounding=self.rounding+self._gamma(len(idx))*total+self._gamma(1)*np.max(np.abs(self.values))
                    if len(idx)<p*.15 and skipped+rounding<=self.atol:
                        self.values+=diff[idx]@self.kernel[idx]
                        self.base[idx]=d[idx]
                        self.rounding=float(rounding)
                        self.log['appliedPairs']+=len(idx)
                        action='delta'
        if action=='full' and not self.disabled and self.atol>0:
            self.values=d@self.kernel
            self.base=d.copy()
            self.rounding=self._gamma(p)*float(np.abs(d)@self.maxima)
            self.log['appliedPairs']+=p
            skipped=0.
        if self.disabled or not self.atol:
            action='fresh'
            estimate=None
        else:
            estimate=self.h+self.values[self.index]
        self.log[action]+=1
        self.age+=1
        bound=float(self.rounding+skipped) if estimate is not None else None
        self.last=dict(action=action,screeningHa=skipped,estimatedBoundHa=bound,checked=False)
        if estimate is None or final or self.age>=self.rebuild or not (bound<=self.atol):
            # Fresh PySCF J/K, no previous-density argument or screening.
            vj,vk=scf.hf.dot_eri_dm(self.eri,d[self.index],hermi=1)
            exact=self.h+(vj-.5*vk)
            if not np.isfinite(exact).all():
                raise RuntimeError('Nonfinite fresh Fock matrix')
            if estimate is not None:
                error=float(np.max(np.abs(estimate-exact)))
                passed=bool(error<=self.atol)
                self.log['checks']+=1
                self.last.update(checked=True,maxErrorHa=error,passed=passed)
                if not passed:
                    self.disabled=True
                    self.log['failures']+=1
            self.last['returned']='fresh'
            self.base=None
            self.age=0
            return exact
        self.last['returned']=action
        return estimate

    def finish(self, dm):
        """Always return the fresh Fock and invalidate the incremental state."""
        return self.update(dm,final=True)
