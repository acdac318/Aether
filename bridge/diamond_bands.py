"""Symmetry-adapted interpolation for the fixed, two-site diamond s,p model.

The seed matrices are taken in the original (nonorthogonal) AO basis.
All k coordinates are in primitive reciprocal lattice units. Refuse other
cells or orbital orders rather than applying invalid point operations.
"""
from itertools import permutations, product
import math
import time

import numpy as np


A = np.ones((3, 3), dtype=int) - np.eye(3, dtype=int)
INV2 = np.ones((3, 3), dtype=int) - 2*np.eye(3, dtype=int)


def wedge(n):
    """One k per orbit of the 48 signed permutations on an fcc mesh.

    Conventional coordinates g = 2 k A^-1 are equivalent modulo 2n,
    also under g -> g + n(1,1,1). Fold signs and permutations first.
    """
    a, b, c = np.indices((n+1,)*3, dtype=np.int32)
    keep = ((a >= b) & (b >= c) & ((a-b)%2 == 0) & ((b-c)%2 == 0)
            & ((a+c < n) | ((a+c == n) & (2*b <= n))))
    return (np.stack((a[keep], b[keep], c[keep]), axis=1) @ A // 2) % n


def operations():
    """Spatial rotation and possible sublattice swap in the diamond lattice."""
    sites = np.array([[0, 0, 0], [.5, .5, .5]])
    for p in permutations(range(3)):
        for s in product((-1, 1), repeat=3):
            t = np.eye(3, dtype=int)[list(p)]*s
            swap = int(math.prod(s) < 0)
            dst = np.array([swap, 1-swap])
            shifts = (sites@t + sites[swap] - sites[dst]) @ INV2 / 2
            assert np.array_equal(shifts, np.rint(shifts))
            u = np.eye(4)
            u[1:, 1:] = t
            yield INV2@t@A//2, dst, shifts.astype(int), u


def expand(k, samples, n):
    """Populate each star, averaging its little group. Input (points,2,8,8)."""
    mats = np.zeros((n, n, n, 2, 8, 8), complex)
    count = np.zeros((n, n, n), int)
    for transform, dst, shifts, u in operations():
        q = k@transform % n
        ix = tuple(q.T)
        count[ix] += 1
        for i,j in product(range(2),repeat=2):
            ix2 = ix+(slice(None),slice(4*dst[i],4*dst[i]+4),slice(4*dst[j],4*dst[j]+4))
            phase = np.exp(2j*np.pi/n*(q@(shifts[j]-shifts[i])))
            block = samples[:,:,4*i:4*i+4,4*j:4*j+4]
            mats[ix2] += (u.T@block@u)*phase[:,None,None,None]
    if not count.all():
        raise ValueError('Incomplete training stars')
    mats /= count[...,None,None,None]
    minus = (-np.arange(n))%n
    tr = mats[np.ix_(minus,minus,minus)].conj()
    # The GTH FFT mesh need not be invariant under a quarter-cell shift.
    # Enforce spin-free time reversal only after checking the raw defect.
    if abs(tr-mats).max() > 5.e-5:
        raise ValueError('Symmetry residual exceeds the interpolation budget')
    return (mats+tr)*.5


def hoppings(full, shortest=True):
    """Resolve Fourier aliases by actual pair distance. Share boundary ties."""
    n = len(full)
    h = np.fft.fftn(full,axes=(0,1,2))/n**3
    if np.max(abs(h.imag))>1.e-8:
        raise ValueError('Time reversal failed')
    r = np.indices((n,)*3).reshape(3,-1).T
    r = (r+n//2)%n-n//2
    aliases = r[:,None,:]+n*np.array(list(product((-1,0,1), repeat=3))) if shortest else r[:,None,:]
    blocks = {}
    ht = h.real.reshape(n**3,2,8,8)
    for i,j in product(range(2), repeat=2):
        # Four times the fractional displacement gives exact integer ties.
        d = (4*aliases+j-i)@A
        d2 = (d*d).sum(axis=-1)
        keep = d2==d2.min(axis=1, keepdims=True)
        s, t = slice(i*4,i*4+4), slice(j*4,j*4+4)
        vals = ht[:,:,s,t]/keep.sum(1)[:,None,None,None]
        for (row,col) in zip(*np.where(keep)):
            key = tuple(aliases[row,col])
            if key not in blocks:
                blocks[key] = np.zeros((2,8,8))
            blocks[key][:,s,t] = vals[row]
    R = np.asarray(list(blocks))
    H = np.array(list(blocks.values()))
    opposite = np.array([blocks[tuple(-v)] for v in R]).swapaxes(-1,-2)
    if np.max(abs(H-opposite)) > 1.e-8:
        raise ValueError('Hermiticity failed')
    return R, (H+opposite)*.5


def solve_pairs(mats):
    """Cholesky reduction of H c = e S c. Never clip overlap eigenvalues."""
    h, s = mats[:,0], mats[:,1]
    l = np.linalg.cholesky(s)
    tmp = np.linalg.solve(l,h)
    a = np.linalg.solve(l,tmp.conj().swapaxes(1,2))
    return np.linalg.eigvalsh(a)


def evaluate(k, R, H):
    h = H.reshape(len(R),-1)
    pairs = np.exp((2j*np.pi)*(k@R.T))@h
    return solve_pairs(pairs.reshape(-1,2,8,8))


def evaluate_grid(n, k, R, H, stop=math.inf):
    """Factor the lattice sum along three axes. Reuse shared rows of k.
    The FFT is only used on complete final axes for exhaustive verification.
    """
    if time.perf_counter()>stop:
        raise TimeoutError('Diamond search exceeded its deadline')
    m = int(abs(R).max())
    p = m*2+1
    phase = np.exp(2j*np.pi/n*np.arange(n)[:,None]*np.arange(-m,m+1))
    # x and then y use phase contractions shared by all z.
    grid = np.zeros((p,p,p,128))
    grid[tuple((R+m).T)] = H.reshape(len(H),128)
    spectra = np.empty((len(k),8))
    # Group by x, then use a matrix product per y for all needed z.
    order = np.argsort(k[:,0]*n+k[:,1])
    q = k[order]
    cuts = np.r_[0, np.flatnonzero(np.diff(q[:,0]))+1,len(q)]
    for l,r in zip(cuts[:-1],cuts[1:]):
        if time.perf_counter()>stop:
            raise TimeoutError('Diamond search exceeded its deadline')
        tmp = (phase[q[l,0]] @ grid.reshape(p,-1)).reshape(p,-1)
        rows, mapping = np.unique(q[l:r,1], return_inverse=True)
        cols = (phase[rows]@tmp).reshape(len(rows),p,128)
        mapping = mapping.reshape(-1)
        for start in range(l,r,512):
            end = min(start+512,r)
            h = np.einsum('ij,ijk->ik', phase[q[start:end,2]], cols[mapping[start-l:end-l]])
            spectra[order[start:end]] = solve_pairs(h.reshape(-1,2,8,8))
    return spectra

def dense_gap(n, R, H, stop=math.inf):
    """Independent full search via 2D inverse FFT and symmetric orthogonalization."""
    top,bottom = -math.inf,math.inf
    y,z = (R[:,1:]%n).T
    for i in range(n):
        if time.perf_counter()>stop:
            raise TimeoutError('Dense audit exceeded its deadline')
        slab = np.zeros((n,n,2,8,8),complex)
        np.add.at(slab,(y,z),np.exp((2j*np.pi*i/n)*R[:,0])[:,None,None,None]*H)
        plane = np.fft.ifft2(slab, axes=(0,1))*n**2
        f,s = plane.reshape(-1,2,8,8).transpose(1,0,2,3)
        e,u = np.linalg.eigh(s)
        if e.min()<=0:
            raise ValueError('Nonpositive overlap in full-grid check')
        y1 = u/np.sqrt(e)[:,None,:]
        levels = np.linalg.eigvalsh(y1.conj().swapaxes(1,2)@f@y1)
        top = max(top, levels[:,3].max())
        bottom = min(bottom, levels[:,4].min())
    return float(bottom-top)


def unpack(m):
    if (not isinstance(m,dict) or m.get('format')!='aether.diamond.sp.v1' or
        m.get('trainingMesh')!=9 or set(m)!={'format','trainingMesh','real','imag','probeK','probeEV'}):
        raise ValueError('Expected the diamond GTH-SZV 9³ AO model')
    k = wedge(9)
    arrays = []
    for name,shape in (('real',(len(k),2,8,8)),('imag',(len(k),2,8,8)),
                       ('probeK',(66,3)),('probeEV',(66,2))):
        x = np.asarray(m[name])
        if (x.shape!=shape or x.dtype.kind not in 'fiu' or
            not np.isfinite(x).all() or np.max(abs(x))>1000):
            raise ValueError('Malformed diamond data: '+name)
        arrays.append(x)
    real,imag,probes,refs = arrays
    if len(np.unique(probes,axis=0))!=66 or abs(probes).max()>.5:
        raise ValueError('Invalid reference k points')
    seed = real+1j*imag
    if abs(seed-seed.conj().swapaxes(-2,-1)).max()>1.e-8:
        raise ValueError('Non-Hermitian training matrices')
    full = expand(k,seed,9)
    R,H = hoppings(full)
    # Validate outside the training grid. The reference subset includes Γ
    # and other special positions, so report off-grid coverage separately.
    delta = evaluate(probes,R,H)[:,3:5]-refs
    off = (abs(probes*9-np.rint(probes*9))>1.e-10).any(axis=1)
    if off.sum()<60:
        raise ValueError('Too few independent reference points')
    defect = abs(full[tuple(k.T)]-seed).max()
    if defect>5.e-5 or abs(delta).max()>1.e-4:
        raise ValueError('Model failed symmetry or fixed-density reference checks')
    stats = dict(probeCount=len(probes),offGrid=int(off.sum()),
                 maxProbeErrorEV=float(abs(delta).max()),
                 rmsProbeErrorEV=float(np.sqrt((delta**2).mean())),
                 maxSymmetryChange=float(defect),
                 oldProbeSeparationEV=float(refs[1,1]-refs[0,0]),
                 interpolatedSeparationEV=float(refs[1,1]-refs[0,0]+delta[1,1]-delta[0,0]))
    return R,H,stats


def search(j,stop):
    t = time.perf_counter()
    mesh = j.get('mesh')
    if (not isinstance(mesh,list) or len(mesh)!=3 or
            any(type(n)!=int or n!=mesh[0] or not 1<=n<=128 for n in mesh)):
        raise ValueError('Use a cubic mesh up to 128³ for diamond')
    if j.get('occupied')!=4 or any(key in j for key in ('hrText','hoppingEV','gapEV')):
        raise ValueError('Use the diamond AO model by itself with 4 occupied bands')
    n = mesh[0]
    k = wedge(n)
    if j['maxPoints']<len(k):
        raise ValueError(f'This mesh needs {len(k)} unique k points. Increase maxPoints.')
    R,H,probe = unpack(j['diamondAO'])
    vals = evaluate_grid(n,k,R,H,stop)
    v,c = vals[:,3], vals[:,4]
    vk,ck = int(v.argmax()),int(c.argmin())
    gap = float(c[ck]-v[vk])
    if not np.isfinite(vals).all():
        raise ValueError('Nonfinite bands')
    # The extra path is for display, not part of the finite-mesh search.
    x = np.linspace(0,1,49)
    plot = evaluate(x[:,None]*np.array([[0,.5,.5]]),R,H)[:,3:5]-v[vk]
    dt = time.perf_counter()-t
    audit = None
    tol = j['toleranceEV']
    if j['audit']:
        t = time.perf_counter()
        b = dense_gap(n,R,H,stop)
        audit = dict(gridGapEV=b,absoluteErrorEV=abs(gap-b),additionalPoints=n**3,
                     agrees=bool(abs(gap-b)<=tol),seconds=time.perf_counter()-t)
    # Full sampling of the finite symmetric model only. These residuals are
    # measured holdouts, never an interpolation bound or experimental error.
    status = 'all-points'
    if 2*probe['maxProbeErrorEV']>tol or (audit and not audit['agrees']):
        status='unresolved'
    warnings=['All reciprocal stars of the projected 9³ AO model, with direct checks at 66 points. The checks do not bound unobserved errors.',
              'Fixed 2³ SCF and minimal basis. This Kohn–Sham separation is not a converged material or optical gap.']
    if status=='unresolved':
        warnings.append('The two-band validation residual or full-grid difference exceeds the requested tolerance.')
    history=[dict(points=len(k),lower=gap,upper=gap)]
    return history,status,n**3,'Diamond · GTH-SZV · LDA/VWN · AO 9³',warnings,dict(
        estimateEV=gap,vbmIndex=k[vk].tolist(),cbmIndex=k[ck].tolist(),
        selectionSeconds=dt,audit=audit,foldedAxes=[],searchDomain=len(k),validation=probe,
        bandEdgesEV=[float(v[vk]),float(c[ck])],pathEV=np.column_stack((x,plot)).tolist())

