"""Optional in-core singlet NEO-TDDFT response for real GGA/hybrid orbitals.

M = A - B contains the exchange contribution and orbital gaps.
P = A + B also contains the Coulomb, XC and EPC kernels.
Build each common block once, then solve the symmetric Cholesky problem.
The parent solver owns state formatting and all fallback paths.
"""
import math
import numpy as np
from pyscf import ao2mo, lib
from scipy.linalg import cholesky, eigh, solve_triangular


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _electronic(mf, co, cv, hybrid):
    """Use the unmodified ground-state ERIs to form only the needed MO blocks."""
    no, nv = co.shape[1], cv.shape[1]
    n = no*nv
    ovov = ao2mo.incore.general(mf._eri, (co,cv,co,cv), compact=False).reshape(no,nv,no,nv)
    oovv = ao2mo.incore.general(mf._eri, (co,co,cv,cv), compact=False).reshape(no,no,nv,nv)
    gaps = mf.mo_energy[mf.mo_occ==0] - mf.mo_energy[mf.mo_occ==2,None]
    ka = oovv.transpose(0,2,1,3).reshape(n,n)
    kb = ovov.transpose(0,3,2,1).reshape(n,n)
    m = np.diag(gaps.ravel()) - hybrid*(ka-kb)
    p = np.diag(gaps.ravel()) + 4*ovov.reshape(n,n) - hybrid*(ka+kb)
    return m, p


def _xc_tiles(mf, co, cv):
    """Generate occupied/virtual values and gradients with the GGA kernel in one pass."""
    ni, mol = mf._numint, mf.mol
    for ao, mask, weights, _ in ni.block_loop(mol, mf.grids, mol.nao, 1, max_memory=32):
        occ, vir = ao @ co, ao @ cv
        rho = np.einsum('xgi,gi->xg', occ, occ[0])
        rho[0] *= 2
        rho[1:] *= 4
        fxc = ni.eval_xc_eff(mf.xc,rho,deriv=2,xctype='GGA',spin=0)[2] * weights
        for start in range(0,len(weights),1024):
            sl = slice(start,start+1024)
            yield occ[:,sl], vir[:,sl], fxc[:,:,sl]


def _xc_dense(mf, co, cv, p):
    """Add 4 T^T f_xc T using a fixed working set, including both product gradients."""
    n = co.shape[1]*cv.shape[1]
    for o,v,wf in _xc_tiles(mf,co,cv):
        t = o[:,:,:,None] * v[0,:,None,:]
        t[1:] += o[0,:,:,None] * v[1:,:,None,:]
        t = t.reshape(4,-1,n)
        weighted = np.einsum('xyg,ygn->xgn',wf,t)
        p += 4 * (weighted.reshape(-1,n).T @ t.reshape(-1,n))


def _nuclear(ps, grids, nuclear, repulsion, co, cv, p, functional, epc, site_epc, tiles):
    """Add electron–nucleus response and pairwise nuclear Coulomb blocks."""
    no, nv = co.shape[1], cv.shape[1]
    n = no * nv
    slices = []
    start = n
    for i,(site,(e,u)) in enumerate(zip(ps,nuclear)):
        sl = slice(start, start+len(e)-1)
        slices.append(sl)
        start = sl.stop
        # Contract the occupied nuclear orbital first, then the occupied electrons.
        a = site['eri']
        na = a.shape[0]
        b = a.reshape(-1,a.shape[-1]) @ u[:,0]
        b = b.reshape(na,na,-1) @ u[:,1:]
        b = (co.T @ b.reshape(na,-1)).reshape(no,na,-1)
        p[:n,sl] = -2*math.sqrt(2) * (cv.T @ b).reshape(n,-1)
        p[sl,sl] = np.diag(e[1:]-e[0])
        if functional != 'none':
            w,ao,phi = grids[i]
            o, v, y = ao@co, ao@cv, phi@u
            re = 2*np.einsum('gi,gi->g',o,o)
            rp = y[:,0]**2
            d,h = epc(re*rp,curvature=True,functional=site_epc(functional,site['isotope']))
            g = (h-d)*.5
            p[sl,sl] += 2*(y[:,1:].T @ ((w*g*re)[:,None]*y[:,1:]))
            ew = 4*w*g*rp/np.maximum(re,1.e-100)
            nw = (2*math.sqrt(2)*w*(d+g)*y[:,0])[:,None] * y[:,1:]
            if tiles is not None:
                # The EPC electron kernel uses only values, with the factor of four in ew.
                tiles.append((o[None,:,:],v[None,:,:],ew[None,None,:]))
            for first in range(0,len(w),2048):
                idx = slice(first,first+2048)
                t = (o[idx,:,None] * v[idx,None,:]).reshape(-1,n)
                if tiles is None:
                    p[:n,:n] += t.T @ (ew[idx,None]*t)
                p[:n,sl] += t.T @ nw[idx]
        p[sl,:n] = p[:n,sl].T
    for (i,j),eri in repulsion.items():
        u,v = nuclear[i][1],nuclear[j][1]
        z = np.einsum('ijxy,i,ja,x,yb->ab',eri,u[:,0],u[:,1:],v[:,0],v[:,1:],optimize=True)
        p[slices[i],slices[j]] = 2*z
        p[slices[j],slices[i]] = 2*z.T
    return slices


def _action(tiles, x):
    """Apply the electronic part of P from grid tiles. Columns are trial vectors."""
    no,nv = tiles[0][0].shape[-1],tiles[0][1].shape[-1]
    vectors = np.ascontiguousarray(x[:no*nv].T).reshape(-1,no,nv)
    result = np.zeros_like(vectors)
    for o,v,w in tiles:
        for i,z in enumerate(vectors):
            density = np.einsum('xgi,gi->xg',o,v[0]@z.T)
            if len(o)>1:
                density[1:] += np.einsum('xga,ga->xg',v[1:],o[0]@z)
            weighted = np.einsum('xyg,yg->xg',w,density)
            result[i] += o[0].T @ np.einsum('xg,xga->ga',weighted,v)
            if len(o)>1:
                result[i] += np.einsum('xg,xgi->gi',weighted[1:],o[1:]).T @ v[0]
    return result.reshape(len(vectors),-1).T


def _davidson(l, t, roots, tiles):
    """Solve L^T P L using the exact non-grid model as a preconditioner only."""
    spectrum,q = eigh(t)
    n = len(t)
    block = min(n,roots+2)
    # Include all symmetry sectors even if the lowest model orbitals share parity.
    seed = q[:,:block] + np.random.default_rng(5432).normal(size=(n,block))*1.e-6/math.sqrt(n)
    basis = np.empty((n,0))
    images = np.empty_like(basis)
    calls = 0
    for iteration in range(1,61):
        for _ in range(2):
            seed -= basis @ (basis.T @ seed)
        new,s,_ = np.linalg.svd(seed,full_matrices=False)
        new = new[:,s>max(1.e-11,s[0]*1.e-9)]
        _check(new.shape[1]>0,'Response subspace stalled')
        grid = _action(tiles,l@new)
        images = np.column_stack((images,t@new + l[:len(grid)].T @ grid))
        basis = np.column_stack((basis,new))
        calls += new.shape[1]
        h = basis.T @ images
        vals,vec = eigh((h+h.T)*.5)
        w2 = vals[:roots]
        _check(w2[0]>1.e-12,'Unstable NEO response')
        states = basis @ vec[:,:roots]
        r = images @ vec[:,:roots] - states*w2
        errors = np.linalg.norm(solve_triangular(l.T,r,lower=False),axis=0)/np.sqrt(2*np.sqrt(w2))
        if errors.max()<1.e-10:
            return w2,states,dict(responseIterations=iteration,responseMatvecs=calls+roots,
                                  responseSubspace=basis.shape[1])
        corrections = []
        for i in np.flatnonzero(errors>=1.e-10):
            # Project out the current root before using the shifted inverse.
            denom = spectrum - w2[i]
            denom[np.abs(denom)<1.e-12] = 1.e-12
            u = states[:,i]
            a,b = (q @ ((q.T @ np.column_stack((r[:,i],u))) / denom[:,None])).T
            d = (u@a)*b - (u@b)*a
            size = np.linalg.norm(d)
            _check(size>0 and np.isfinite(size),'Singular model preconditioner')
            corrections.append(d/size)
        seed = np.column_stack(corrections)
        if basis.shape[1]+seed.shape[1]>max(64,8*roots):
            basis = basis @ vec[:,:block]
            images = images @ vec[:,:block]
    raise ValueError('Model-preconditioned response failed to converge')


def _roots(m,p,roots,tiles=None):
    _check(max(np.abs(m-m.T).max(),np.abs(p-p.T).max())<1.e-8,'Nonsymmetric NEO response')
    # Reject the same near-zero eigenvalues as the spectral square root in _casida.
    cholesky(m - 1.e-10*np.eye(len(m)),lower=True)
    l = cholesky(m,lower=True)
    t = l.T @ p @ l
    t = (t+t.T)*.5
    if tiles is None:
        w2,z = eigh(t,subset_by_index=[0,roots-1])
        stats = dict(responseSolver='direct',responseKernel='in-core-mo')
    else:
        w2,z,stats = _davidson(l,t,roots,tiles)
        stats.update(responseSolver='iterative',responseKernel='mo-davidson')
    _check(w2[0]>1.e-12,'Unstable NEO response')
    omega = np.sqrt(w2)
    plus = (l@z)/np.sqrt(omega)
    minus = solve_triangular(l.T,z,lower=False)*np.sqrt(omega)
    _check(np.abs(plus.T@minus-np.eye(roots)).max()<1.e-8,'NEO normalization failed')
    r = p@plus-minus*omega
    if tiles is not None:
        grid = _action(tiles,plus)
        r[:len(grid)] += grid
    residual = np.linalg.norm(np.vstack((r,m@minus-plus*omega)),axis=0)/math.sqrt(2)
    _check(np.max(residual)<2.e-9,'NEO response residual too large')
    return omega,plus,minus,residual,stats


def _try(mf,ps,grids,nuclear,repulsion,roots,ground,functional,epc,site_epc,states):
    co = mf.mo_coeff[:,mf.mo_occ==2]
    cv = mf.mo_coeff[:,mf.mo_occ==0]
    gaps = np.concatenate([e[1:]-e[0] for e,_ in nuclear])
    n = co.shape[1] * cv.shape[1]
    total = n + len(gaps)
    ni = mf._numint
    rsh,_,hybrid = ni.rsh_and_hybrid_coeff(mf.xc,mf.mol.spin)
    _check(mf._eri is not None and not mf.mol.spin and not mf.mol.cart and not rsh
           and not mf.do_nlc() and ni._xc_type(mf.xc)=='GGA'
           and not getattr(mf,'with_df',None) and mf.mo_coeff.dtype==np.float64
           and mf.grids.coords is not None, 'Unsupported NEO response reference')
    _check(total<=640 and mf.mol.nao<=64, 'Large response, use paired matrix-free solver')
    scratch = 64.e6 + 8*(16*total**2 + 2*mf.mol.nao**4 + 16*1024*n)
    iterative = n>156
    if iterative:
        scratch += 8*((4*mf.mol.nao+16)*len(mf.grids.weights)
                      + sum((mf.mol.nao+1)*len(g[0]) for g in grids))
    _check(scratch < (.8*mf.max_memory-lib.current_memory()[0])*1.e6, 'Response memory budget')
    m,p = np.zeros((total,total)),np.zeros((total,total))
    m[:n,:n],p[:n,:n] = _electronic(mf,co,cv,hybrid)
    m[n:,n:] = np.diag(gaps)
    tiles = None
    if iterative:
        tiles = [(o,v,w*4) for o,v,w in _xc_tiles(mf,co,cv)]
    else:
        _xc_dense(mf,co,cv,p[:n,:n])
    slices = _nuclear(ps,grids,nuclear,repulsion,co,cv,p,functional,epc,site_epc,tiles)
    omega,plus,minus,residual,stats = _roots(m,p,roots,tiles)
    stats['responseDimension'] = total
    return states(mf,ps,nuclear,ground,co,cv,slices,omega,plus,minus,residual,stats)


def solve(mf,ps,grids,nuclear,repulsion,roots,ground,functional,standard,epc,site_epc,states):
    args = (mf,ps,grids,nuclear,repulsion,roots,ground,functional)
    try:
        return _try(*args,epc,site_epc,states)
    except (ValueError,MemoryError,np.linalg.LinAlgError,FloatingPointError,NotImplementedError) as error:
        # Exit the exception block before retrying so all work arrays are freed.
        reason = str(error)
    result,stats = standard(*args,'auto')
    stats['responseFallback'] = reason
    return result,stats
