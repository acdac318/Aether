"""Localized spherical Gaussian shells and Ewald differences for periodic NEO.

All coordinates and exponents here are in atomic units. A density is a column of
lower-triangle coefficients, with off-diagonal entries counted twice. Potentials
are packed in the same order without doubling or division by orbital overlaps.
"""
from math import pi, prod, sqrt

import numpy as np
from scipy import fft
from scipy.special import erfc

BOHR_A = 0.529177210903
SHELLS = 'spdf'


def check(ok, text):
    if not ok:
        raise ValueError(text)


def dimensions(shells):
    check(type(shells) is dict and not (set(shells) - set(SHELLS)) and shells.get('s'),
          'Specify uncontracted s, p, d, f exponents including s')
    n = 0
    for degree, name in enumerate(SHELLS):
        a = shells.get(name, [])
        check(type(a) is list and len(a) <= 10 and
              all(type(x) in (float, int) and 1 <= x <= 1000 for x in a)
              and all(y > x for x, y in zip(a, a[1:])),
              'Use increasing Gaussian exponents in [1,1000] per shell (bohr⁻²)')
        n += len(a) * (2 * degree + 1)
    check(1 <= n <= 28, 'Limit the localized basis to 28 angular orbitals per nucleus')
    return n


def _translations(basis, radius, shift):
    # Bounds from the column norms of the inverse row basis. Include any
    # translation bringing a fractional displacement into the search ball.
    n = np.ceil(radius*np.linalg.norm(np.linalg.inv(basis), axis=0)+abs(shift)).astype(int)
    check(prod(int(k)*2+1 for k in n) < 500000, 'Cell too skewed for the requested Ewald sum')
    t = np.stack(np.meshgrid(*[np.arange(-k,k+1) for k in n]), axis=-1).reshape(-1,3)
    v = (t + shift) @ basis
    r = np.linalg.norm(v, axis=1)
    return v[r<=radius],r[r<=radius]


class Angular:
    def __init__(self, shells):
        from pyscf import gto
        self.nao = dimensions(shells)
        basis = [[l, [float(x), 1.]] for l,name in enumerate(SHELLS) for x in shells.get(name, [])]
        self.minimum = min(b[1][0] for b in basis)
        self.mol = m = gto.M(atom='H 0 0 0', unit='bohr', basis={'H':basis},
                             cart=False, spin=1, verbose=0)
        self.s = m.intor('int1e_ovlp', hermi=1)
        check(np.linalg.eigvalsh(self.s)[0] > 1e-8, 'Near-dependent nuclear functions')
        self.T = m.intor('int1e_kin', hermi=1)
        self.labels = [s.split()[-1] for s in m.ao_labels()]
        self.pair = np.tril_indices(self.nao)
        self.npair = len(self.pair[0])
        self._s = self.s[self.pair]
        self._r = m.intor('int1e_r')
        self._rr = m.intor('int1e_rr').reshape(3,3,self.nao,self.nao)
        self._multiplicity = np.where(self.pair[0] == self.pair[1],1.,2.)
        self._ell = np.repeat([m.bas_angular(i) for i in range(m.nbas)],np.diff(m.ao_loc_nr()))

    def weights(self,c):
        c = np.asarray(c)
        check(c.shape==(self.nao,) and np.isrealobj(c), 'One real coefficient for each nuclear AO')
        i,j = self.pair
        return c[i]*c[j]*self._multiplicity

    def matrix(self,v):
        h = np.empty_like(self.s)
        h[self.pair] = v
        h[self.pair[::-1]] = v
        return h

    def eval(self,coords_bohr):
        return self.mol.eval_gto('GTOval_sph', np.asarray(coords_bohr,dtype=float))

    def observables(self,c):
        c = np.asarray(c)
        norm = c @ self.s @ c
        check(abs(norm - 1.) < 1e-6,'Unnormalized nuclear state')
        mu = np.einsum('a,iab,b->i', c,self._r,c)*BOHR_A/norm
        moment = np.einsum('a,ijab,b->ij', c,self._rr,c)*BOHR_A**2/norm
        cov = moment - np.outer(mu,mu)
        pop = c*(self.s@c)/norm
        return dict(normalization=float(norm), meanOffsetA=mu.tolist(), covarianceA2=cov.tolist(),
                    rmsA=sqrt(np.trace(cov)), rmsFromCenterA=sqrt(np.trace(moment)),
                    angularPopulation={s:float(pop[self._ell==i].sum()) for i,s in enumerate(SHELLS)})

    def form(self,gv):
        """Return the centered analytic AO-product transform with exp(-i G.r)."""
        from pyscf.gto.ft_ao import ft_aopair
        return ft_aopair(self.mol,np.asarray(gv,dtype=float),aosym='s2')

    def delta(self,gv,grid,dv,si,ionic,ids,check_time=None):
        """Electronic grid potentials for a *difference* from fixed GTH sites.

        GTH H has no nonlocal projector. The complete GTH potential is convolved
        with each centered pair density. At G=0 its difference is exactly zero.
        The real transform consumes a packed half grid, shared across sites.
        """
        grid = tuple(int(k) for k in grid)
        nx,ny,nz = grid
        check(all(k%2 for k in grid),'Use an odd periodic FFT grid for angular nuclear orbitals')
        ng,nzhalf = prod(grid),nz//2+1
        check(gv.shape==(ng,3) and np.linalg.norm(gv[0])<1e-12,'Invalid FFT layout')
        cols = np.arange(ng).reshape(grid)[:,:,:nzhalf].reshape(-1)
        nrow,ncol = len(ids)*self.npair,len(cols)
        # Reuse the complex storage as a contiguous real output, consuming
        # whole rows before writing the shorter real rows at the front.
        tmp = np.empty((nrow,ncol),dtype=complex)
        target = tmp.view(np.float64).reshape(-1)[:nrow*ng].reshape(nrow,ng)
        step = max(1,min(16384,1000000//self.npair))
        for start in range(0,ncol,step):
            if check_time:check_time()
            idx = cols[start:start+step]
            diff = self.form(gv[idx]).T - self._s[:,None]
            if start==0:diff[:,0]=0
            for i,j in enumerate(ids):
                tmp[i*self.npair:(i+1)*self.npair,start:start+len(idx)] = diff*(si[j,idx]*ionic[j,idx])
        rows = max(1,1000000//ng)
        for start in range(0,nrow,rows):
            if check_time:check_time()
            arr = tmp[start:start+rows].reshape(-1,nx,ny,nzhalf)
            v = fft.irfftn(arr,s=grid,axes=(1,2,3))
            target[start:start+len(arr)] = v.reshape(len(arr),ng)/dv
        return target

    def _ewald(self,lattice,centers,charges,ids,eta):
        lat = np.asarray(lattice,float)
        vol = abs(np.linalg.det(lat))
        check(vol>1e-6 and np.isfinite(vol),'Invalid cell')
        inv = np.linalg.inv(lat)
        frac = np.asarray(centers)@inv
        q = np.asarray(charges,float)
        check(len(frac)==len(q) and all(q[j]==1 for j in ids) and len(ids)==len(set(ids)),
              'Only unit-charge quantum sites are supported')
        m,n = len(ids), self.npair
        check(1<=m<=8,'Use 1–8 quantum sites')
        if eta is None:
            eta = 4/vol**(1/3)
        check(.05<=eta<=4,'Ewald exponent outside the supported range')
        # Reciprocal tail exp(-G²/4η²), real tail exp(-R²/(η⁻²+α_min⁻¹)).
        # Extra distance accounts for angular factors up to total degree 12.
        rcut = 7.5*sqrt(eta**-2 + self.minimum**-1)
        g,gn = _translations(2*pi*inv.T,13*eta,np.zeros(3))
        g,gn = g[gn>0],gn[gn>0]
        check(len(g)<40000 and m*n<=2400, 'Ewald sum too large for this worker')
        kernel = (4*pi/vol)*np.exp(-.25*(gn/eta)**2)/gn**2
        return lat,frac,q,eta,rcut,g,kernel

    @staticmethod
    def _images(lat,frac,rcut,j,site):
        rel = frac[site]-frac[j]
        rel -= np.rint(rel)
        vectors,distances = _translations(lat,rcut,rel)
        if site==j:
            mask = distances>1e-10
            vectors,distances = vectors[mask],distances[mask]
        check(np.all(distances>.8),'Coincident or very close ions')
        check(len(vectors)<5000,'Too many short-range images')
        return zip(vectors,distances)

    def ion_terms(self,lattice,centers,charges,ids,check_time=None,eta=None):
        """Periodic ion energy relative to point charges, at fixed unit norm.

        Energy is sum_i w_i.const_i + 1/2 sum_ij w_i.pair_ij.w_j. In real
        space exclude only the central self product. The reciprocal component
        includes all cells, so remove exactly the isolated long-range self
        integral there. The point reference has identical net charges.
        """
        ids = list(ids)
        lat,frac,q,eta,rcut,g,kernel = self._ewald(lattice,centers,charges,ids,eta)
        indices = {j:i for i,j in enumerate(ids)}
        m,n = len(ids), self.npair
        s = self._s
        ss = np.outer(s,s)
        a = np.zeros((m,n))
        pair = np.zeros((m,m,n,n))
        # Reciprocal-space charge differences. Both point and distributed
        # terms have identical normalizations, so the G=0 constants cancel.
        tick = check_time or (lambda:None)
        for start in range(0,len(g),2048):
            tick()
            sl = slice(start,start+2048)
            f = self.form(g[sl])
            ph = np.exp(-1j*(np.asarray(centers)@g[sl].T))
            k = kernel[sl]
            classical = q.copy()
            classical[ids]=0.
            p = classical@ph
            for i,j in enumerate(ids):
                u = k*ph[j].conj()
                a[i] += (f.conj().T@(u*p) - s*np.sum(u*p)).real
                for l in range(i,m):
                    if l==i and i>0:continue
                    w = u*ph[ids[l]]
                    pair[i,l] += (f.conj().T@(w[:,None]*f)-ss*w.sum()).real
        with self.mol.with_long_range_coulomb(eta):
            isolated = self.mol.intor('int2e',aosym='s4')-ss*(2*eta/sqrt(pi))
        dimer = self.mol + self.mol
        sh = self.mol.nbas
        slices = (0,sh,0,sh,sh,2*sh,sh,2*sh)
        for i,j in enumerate(ids):
            # All sites share the same localized basis and lattice. Their
            # diagonal blocks are identical, regardless of site offsets.
            if i==0:pair[i,i] -= isolated
            else:pair[i,i] = pair[0,0]
            for site,z in enumerate(q):
                partner = indices.get(site)
                if partner is not None and partner < i:continue
                if partner==i and i>0:continue
                twice = 2*(frac[site]-frac[j])
                symmetric = partner is not None and np.array_equal(twice,np.rint(twice))
                for vec,r in self._images(lat,frac,rcut,j,site):
                    # Inversion-related images give transposed pair matrices.
                    if symmetric and tuple(vec)<(0.,0.,0.):continue
                    tick()
                    ref = erfc(eta*r)/r
                    if partner is None:
                        with self.mol.with_rinv_origin(vec):
                            local = self.mol.intor('int1e_rinv',hermi=1)
                            with self.mol.with_rinv_zeta(eta**2):
                                local -= self.mol.intor('int1e_rinv',hermi=1)
                        a[i] += z*(local[self.pair]-ref*s)
                    else:
                        dimer.set_geom_(np.array([[0.,0.,0.],vec]),unit='bohr',inplace=True)
                        # The direct short-range high-l Rys path can lose
                        # precision for distant f-shell pairs. Subtract the
                        # regular long-range integral from the full ERI.
                        coul = dimer.intor('int2e',shls_slice=slices,aosym='s4')
                        with dimer.with_long_range_coulomb(eta):
                            coul -= dimer.intor('int2e',shls_slice=slices,aosym='s4')
                        coul -= ref*ss
                        pair[i,partner] += coul
                        if symmetric:pair[i,partner] += coul.T
            pair[i,i] = .5*(pair[i,i]+pair[i,i].T)
            for l in range(i):pair[i,l]=pair[l,i].T
        return a,pair

    def gradient(self,lattice,centers,charges,ids,coeffs,gv,grid,dv,si,ionic,rho,check_time=None,*,
                 delta=None,density_g=None):
        """Cartesian derivative of the angular correction only, Ha/bohr.

        Fixed lattice, real-space electron density, centered nuclear coefficients.
        The base Hamiltonian, moving electronic basis and EPC derivatives are
        separate terms in the caller's full gradient.
        """
        ids = list(ids)
        lat,frac,q,eta,rcut,g,kernel = self._ewald(lattice,centers,charges,ids,None)
        tick = check_time or (lambda:None)
        w = np.stack([self.weights(c) for c in coeffs])
        check(len(w)==len(ids) and np.max(np.abs(w@self._s-1.))<1e-6,
              'Normalized nuclear coefficients required for angular gradient')
        grad = np.zeros_like(centers,dtype=float)
        # E_delta = sum rho * ifft(deltaV_G). The normalization dv cancels.
        # Translation of one site contributes -i G to its phase derivative.
        ng = prod(grid)
        check(len(rho)==ng and gv.shape==(ng,3) and dv>0., 'Invalid angular derivative grid')
        if delta is not None and density_g is not None and all(n%2 for n in grid):
            # delta already contains the shifted pair potentials / dv. Recover
            # only one spectrum per site instead of rebuilding all AO forms.
            check(delta.shape==(len(ids)*self.npair,ng) and density_g.size==ng,
                  'Angular gradient requires the matching electronic grid')
            half = grid[-1]//2+1
            rg = density_g.reshape(grid)[...,:half]  # ifftn(rho)
            ghalf = gv.reshape((*grid,3))[:,:,:half,:]
            for i,site in enumerate(ids):
                tick()
                v = w[i] @ delta[i*self.npair:(i+1)*self.npair]
                product = fft.rfftn(v.reshape(grid))
                product *= rg
                # Odd grid: kz=0 is complete, all other planes have partners.
                product.imag[:,:,1:] *= 2.
                grad[site] += dv*np.einsum('ijk,ijkd->d',product.imag,ghalf)
        else:
            rg = fft.fftn(np.asarray(rho).reshape(grid)).ravel().conj()/ng
            step = max(1,min(16384,1000000//self.npair))
            for start in range(0,ng,step):
                tick()
                sl = slice(start,start+step)
                form = w @ (self.form(gv[sl]).T-self._s[:,None])
                grad[ids] += (form*si[ids,sl]*ionic[ids,sl]*rg[sl]).imag @ gv[sl]
        # Reciprocal Ewald part. Both isolated self integrals are translation
        # invariant. Real-space self images also have zero derivative.
        for start in range(0,len(g),2048):
            tick()
            sl = slice(start,start+2048)
            point = q[:,None]*np.exp(-1j*(np.asarray(centers)@g[sl].T))
            spread = point.copy()
            spread[ids] *= w@self.form(g[sl]).T
            prod_diff = spread*spread.sum(axis=0).conj()-point*point.sum(axis=0).conj()
            grad += (prod_diff.imag*kernel[sl])@g[sl]
        indices = {j:i for i,j in enumerate(ids)}
        dm = [np.outer(c,c) for c in coeffs]
        dimer = self.mol + self.mol
        sh = self.mol.nbas
        slices = (0,sh,0,sh,sh,sh*2,sh,sh*2)
        for i,j in enumerate(ids):
            for site,z in enumerate(q):
                partner = indices.get(site)
                if partner is not None and partner<=i:continue
                for vec,r in self._images(lat,frac,rcut,j,site):
                    tick()
                    # vec points from orbital i to the source site. The
                    # derivative of a centered basis is minus its spatial
                    # derivative. Both AOs of a density must be translated.
                    if partner is None:
                        with self.mol.with_rinv_origin(vec):
                            local = self.mol.intor('int1e_iprinv',comp=3)
                            with self.mol.with_rinv_zeta(eta**2):
                                local -= self.mol.intor('int1e_iprinv',comp=3)
                        v = -2*np.einsum('xab,ab->x',local,dm[i])
                    else:
                        dimer.set_geom_(np.array([[0.,0.,0.],vec]),unit='bohr',inplace=True)
                        local = dimer.intor('int2e_ip1',comp=3,shls_slice=slices,aosym='s2kl')
                        with dimer.with_long_range_coulomb(eta):
                            local -= dimer.intor('int2e_ip1',comp=3,shls_slice=slices,aosym='s2kl')
                        v = -2*np.einsum('xabk,ab,k->x',local,dm[i],w[partner])
                    ref = vec*(erfc(eta*r)/r**3 + 2*eta/sqrt(pi)*np.exp(-(eta*r)**2)/r**2)
                    diff = z*(v-ref)
                    grad[j] += diff
                    grad[site] -= diff
        return grad

