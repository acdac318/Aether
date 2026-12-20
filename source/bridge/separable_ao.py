"""Periodic real spherical s, p, d Gaussian AOs at Γ on orthogonal lattices."""
import math
import numpy as np


def _harmonics(axes):
    """Monomials in lattice coordinates for PySCF's Cartesian-frame real Y_lm.

    The common primitive factors are (2a/pi)^(3/4) (2 sqrt(a))^l.
    A rotation of the lattice rotates the linear and quadratic forms too.
    """
    powers = np.eye(3, dtype=int)
    forms = np.zeros((5, 3, 3))
    for i, (x, y) in ((0, (0, 1)), (1, (1, 2)), (3, (0, 2))):
        forms[i, x, y] = forms[i, y, x] = .5
    forms[2] = np.diag([-1., -1., 2.]) / math.sqrt(12.)
    forms[4] = np.diag([.5, -.5, 0.])
    rotated = axes @ forms @ axes.T
    return (
        [((0, 0, 0), np.ones(1))],
        [(powers[i], axes[i]) for i in range(3)],
        [(powers[i] + powers[j], rotated[:, i, j] * (1 if i == j else 2))
         for i in range(3) for j in range(i, 3)],
    )


def _moments(n, first, stop, length, center, alpha, order):
    """Sum 1D Gaussian moments over periodic images, including diffuse tails."""
    shifts = math.ceil(math.sqrt(60. / min(alpha)) / length + .5)
    r = np.arange(first, stop, dtype=float) / n - center / length
    r -= np.rint(r)
    d = (r[:, None] + np.arange(-shifts, shifts+1)) * length
    images = np.exp(-alpha[:, None, None] * d**2)
    moments = [images.sum(axis=2)]
    for _ in range(order):
        images *= d
        moments.append(images.sum(axis=2))
    return moments


def _layout(cell, grid, slab):
    lattice = cell.lattice_vectors()
    length = np.linalg.norm(lattice, axis=1)
    axes = lattice / length[:, None]
    if (cell.cart or cell.dimension != 3 or
            np.max(np.abs(axes @ axes.T - np.eye(3))) >= 1e-13 or
            any(cell.bas_angular(i) > 2 for i in range(cell.nbas))):
        raise ValueError('Separable Gamma requires orthogonal 3D cells with spherical s/p/d shells')
    grid = tuple(map(int, grid))
    start, stop, step = slab.indices(math.prod(grid))
    if step != 1:
        raise ValueError('Use a contiguous Gamma slab')
    return length, axes, grid, start, stop


class Blocks:
    """Cache separable orbital factors. Iterate (local slice, F-contiguous AOs).

    The products in an x plane are batched over orbitals. This retains all
    tails, including every diffuse outer shell. For orthorhombic Ice Ic
    GTH-SZV each orbital uses four terms irrespective of the grid volume.
    """
    def __init__(self, cell, grid, check, slab=slice(None)):
        length, axes, self.grid, self.start, self.stop = _layout(cell, grid, slab)
        self.check = check
        nx, ny, nz = self.grid
        plane = ny*nz
        self.first = self.start // plane
        last = (self.stop+plane-1) // plane
        self.nb = cell.nao_nr()
        if self.stop <= self.start:
            return
        harmonics = _harmonics(axes)
        multiplicity = [max(np.count_nonzero(np.array([a for _, a in terms]), axis=0))
                        for terms in harmonics]
        rank = max(cell.bas_nprim(i) * multiplicity[cell.bas_angular(i)]
                   for i in range(cell.nbas))
        # Allow both the last yielded and next block to be alive. Leave room
        # for a contiguous copy at the first and last partial z row.
        storage = (last-self.first+ny+nz) * int(rank) * self.nb * 8
        max_bytes = min(24*2**20, (96*2**20-storage)//3)
        self.rows = min(ny, max_bytes // (8*self.nb*(nz+int(rank))))
        if self.rows < 1:
            raise ValueError('Gamma AO factors exceed the streaming workspace')
        self.x = np.zeros((last-self.first, self.nb, rank))
        self.y = np.zeros((self.nb, ny, rank))
        self.z = np.zeros((self.nb, rank, nz))
        centers = cell.atom_coords() @ axes.T
        offsets = cell.ao_loc_nr()
        for shell in range(cell.nbas):
            check()
            center = centers[cell.bas_atom(shell)]
            ell = cell.bas_angular(shell)
            alpha = cell.bas_exp(shell)
            coeff = cell.bas_ctr_coeff(shell).T * ((2*alpha/np.pi)**.75 * (2*np.sqrt(alpha))**ell)
            x, y, z = [_moments(n, self.first if i == 0 else 0, last if i == 0 else n,
                                length[i], center[i], alpha, ell)
                       for i, n in enumerate(self.grid)]
            ao = offsets[shell]
            for contraction in coeff:
                for m in range(2*ell+1):
                    begin = 0
                    for (i, j, k), angular in harmonics[ell]:
                        if angular[m] == 0:
                            continue
                        piece = slice(begin, begin + len(alpha))
                        self.x[:, ao, piece] = x[i].T * (angular[m] * contraction)
                        self.y[ao, :, piece] = y[j].T
                        self.z[ao, piece] = z[k]
                        begin += len(alpha)
                    ao += 1

    def sampled_gram(self):
        """Return the sampled A.T A, or None when row streaming is cheaper.

        For complete x planes, expand the product of two contracted AOs
        *after* taking the 1D dot products. The same quadrature nodes and
        periodic images enter both methods. No continuum overlap is used.
        """
        _, ny, nz = self.grid
        if self.stop <= self.start or self.start % (ny*nz) or self.stop % (ny*nz):
            return None
        nx, n, r = self.x.shape
        span = nx + ny + nz
        if 2*r*r*span >= nx*ny*nz:
            return None
        # Reserve space for the contiguous factors and two active rank
        # products. A third buffer accounts for BLAS and reductions.
        m = n*r
        available = (64 << 20) - 8*m*span
        batch = min(n, available // (3*8*r*m))
        if batch < 1:
            return None
        axes = [np.ascontiguousarray(t).reshape(m, -1) for t in
                (self.x.transpose(1,2,0), self.y.transpose(0,2,1), self.z)]
        gram = np.empty((n,n))
        for i in range(0,n,batch):
            self.check()
            j = min(n,i+batch)
            rows = slice(i*r,j*r)
            products = axes[0][rows] @ axes[0].T
            for axis in axes[1:]:
                products *= axis[rows] @ axis.T
            gram[i:j] = np.einsum('irjs->ij',products.reshape(j-i,r,n,r))
            del products
        return gram

    def __iter__(self):
        if self.stop <= self.start:
            return
        _, ny, nz = self.grid
        for i, x in enumerate(self.x, self.first):
            plane_start = i * ny * nz
            begin = max(0, (self.start-plane_start)//nz)
            end = min(ny, (self.stop-plane_start+nz-1)//nz)
            for j in range(begin, end, self.rows):
                self.check()
                k = min(j+self.rows, end)
                origin = plane_start + j*nz
                lo, hi = max(origin, self.start), min(plane_start+k*nz, self.stop)
                xy = x[:, None, :] * self.y[:, j:k, :]
                dense = (xy @ self.z).reshape(self.nb, -1).T
                owned = np.asfortranarray(dense[lo-origin:hi-origin])
                yield slice(lo-self.start, hi-self.start), owned
                del dense, owned, xy


def evaluate(cell, grid, check, slab=slice(None)):
    """Evaluate the raw, unorthogonalized AOs for a contiguous C-order slab.

    Each shell is a small matrix product between weighted x factors and yz
    planes. Only boundary planes can be duplicated across MPI ranks.
    """
    length, axes, grid, start, stop = _layout(cell, grid, slab)
    nao = cell.nao_nr()
    if stop <= start:
        return np.empty((0, nao))
    plane = grid[1]*grid[2]
    first, last = start//plane, (stop+plane-1)//plane
    nx = last-first
    ao = np.empty((nao, nx, plane))
    centers = cell.atom_coords() @ axes.T
    harmonics = _harmonics(axes)
    offsets = cell.ao_loc_nr()
    for shell in range(cell.nbas):
        check()
        center = centers[cell.bas_atom(shell)]
        ell = cell.bas_angular(shell)
        alpha = cell.bas_exp(shell)
        coeff = cell.bas_ctr_coeff(shell).T * ((2*alpha/np.pi)**.75 * (2*np.sqrt(alpha))**ell)
        x, y, z = [_moments(n, first if i == 0 else 0, last if i == 0 else n,
                            length[i], center[i], alpha, ell)
                   for i, n in enumerate(grid)]
        terms = harmonics[ell]
        # PySCF orders AOs by contraction, then by spherical harmonic.
        left = np.empty((len(coeff), 2*ell+1, nx, len(terms), len(alpha)))
        right = np.empty((len(terms), len(alpha), grid[1], grid[2]))
        for t, ((i, j, k), angular) in enumerate(terms):
            weight = coeff[:, None, :] * angular[None, :, None]
            np.multiply(weight[:, :, None, :], x[i].T, out=left[:, :, :, t, :])
            np.multiply(y[j][:, :, None], z[k][:, None, :], out=right[t])
        block = ao[offsets[shell]:offsets[shell+1]]
        rank = len(terms) * len(alpha)
        np.matmul(left.reshape(-1, rank), right.reshape(rank, plane),
                  out=block.reshape(-1, plane))
    return ao.reshape(nao, -1).T[start-first*plane:stop-first*plane]


def axial_plan(raw, kernel=None, *, keep_distinct=False):
    """Factor whole z lines exactly when enough Gaussian moments repeat.

    These are dispatch thresholds within the existing streaming workspace.
    An irregular lattice, partial planes or large pair table simply use Blocks.
    No coordinates are rounded and no radial tails are discarded.
    """
    _, ny, nz = raw.grid
    if (raw.start >= raw.stop or raw.start % (ny*nz) or raw.stop % (ny*nz)
            or raw.nb < 64 or nz < 32):
        return None
    n, rank = raw.z.shape[:2]
    storage = raw.x.nbytes + raw.y.nbytes + raw.z.nbytes
    if storage > (16 << 20) or raw.z.nbytes > (8 << 20) or n*n*8 > (4 << 20):
        return None
    _, take, inv = np.unique(raw.z.reshape(n*rank, nz).view('V'+str(8*nz)).ravel(),
                            return_index=True, return_inverse=True)
    m = len(take)
    pairs = m*(m+1)//2
    if 2*m > n or 8*pairs*nz > (30 << 20):
        return None
    # Reserve 24 MiB for the selected contraction and leave room for
    # mappings, the AO operator and temporary factors in the 100 MiB budget.
    width = max(m*n*2 + m*m + pairs + 6*n*rank, (m+nz)*n + 6*n*rank)
    if 8*width > (16 << 20):
        return None
    return Axial(raw, raw.z.reshape(n*rank,nz)[take], inv, kernel, keep_distinct=keep_distinct)


class ZPanels:
    """Group z products by support at a fraction of the FP64 roundoff level.

    Discarded absolute sums are bounded by the budget (eps² by default)
    times the column peak
    or the row scale (product of the two peak factors when supplied,
    actual row peak otherwise). Both directions use exactly the same entries.
    The original table remains available for full final SCF evaluations.
    """
    def __init__(self, zz, m, block=32, scale=None, bound=np.finfo(float).eps**2):
        self.ops = []
        self.projector = None
        self.reverse_z = None
        self.fraction = 1.
        self.loss = 0.
        count,nz = zz.shape
        self.count,self.nz = count,nz
        if nz < 3*block or count < 512:
            return
        block = max(block, (nz+15)//16)
        start = np.arange(0,nz,block)
        end = np.r_[start[1:],nz]
        peaks = np.maximum(zz.max(axis=1),-zz.min(axis=1))
        cols = np.maximum(zz.max(axis=0),-zz.min(axis=0))
        if scale is not None:
            peaks = np.maximum(peaks,scale)
        if not np.any(cols) or not (np.isfinite(peaks).all() and np.isfinite(cols).all()):
            return
        # Reserve a factor four for rounding and underflow. Subnormal
        # thresholds are disabled rather than rounded up to a nonzero value.
        self.allowance = bound
        budget = self.allowance / (4*max(count,nz))
        bits = np.zeros(count,dtype=np.int32)
        for i,(l,h) in enumerate(zip(start,end)):
            slab = zz[:,l:h]
            mx = np.maximum(slab.max(axis=1),-slab.min(axis=1))
            threshold = budget*np.minimum(peaks,cols[l:h].min())
            threshold[threshold<np.finfo(float).tiny] = 0.
            active = mx>threshold
            bits |= active.astype(np.int32)<<i
            discarded = (~active)&(mx>0.)
            if np.any(discarded):
                omitted = mx[discarded]/np.minimum(peaks[discarded],cols[l:h].min())
                self.loss = max(self.loss,float(omitted.max())*max(count,nz))
        all_bits = (1<<len(start))-1
        kinds,labels,sizes = np.unique(bits,return_inverse=True,return_counts=True)
        # Reuse an existing wider panel for small row groups, minimizing
        # extra columns. A superset can only restore discarded samples.
        large = kinds[sizes>=24]
        widths = ((large[:,None]>>np.arange(len(start)))&1)@(end-start)
        targets = large[np.argsort(widths,kind='stable')]
        for index in np.flatnonzero((kinds!=0)&(sizes<24)):
            key = kinds[index]
            match = targets[(targets&key)==key]
            kinds[index] = match[0] if match.size else all_bits
        bits = kinds[labels.ravel()]
        kinds,sizes = np.unique(bits,return_counts=True)
        if len(kinds)>128 or self.loss>self.allowance:
            return
        masks = ((kinds[:,None]>>np.arange(len(start)))&1).astype(bool)
        self.fraction = float(sizes@(masks@(end-start)))/zz.size
        if self.fraction>.80:
            return
        order = np.argsort(bits,kind='stable')
        offsets = np.argsort(order).astype(np.int32)
        a = np.arange(m,dtype=np.int32)
        hi = np.maximum(a[:,None],a)
        self.layout = offsets[hi*(hi+1)//2+np.minimum(a[:,None],a)]
        first = 0
        for mask,n in zip(masks,sizes):
            rows = slice(first,first+n)
            boundaries = np.flatnonzero(np.diff(np.r_[False,mask,False]))
            sections = []
            for begin,stop in boundaries.reshape(-1,2):
                region = slice(start[begin],end[stop-1])
                sections.append((region,zz[order[rows],region]))
            self.ops.append((rows,sections))
            first += n

    def project(self, v, skip=0, out=None):
        if out is None:
            out = np.empty((self.count-skip,len(v)))
        packed = self.projector
        if (packed is not None and skip==packed.skip and 32<=len(v)<=128
                and v.shape==(len(v),self.nz) and v.dtype==np.float64
                and out.shape==(self.count-skip,len(v)) and out.dtype==np.float64
                and out.flags.carray and not np.may_share_memory(v,out)):
            if len(v) in packed.verified:
                packed.project(v,out)
                return out
            # Different BLAS builds can reduce in different orders. Check each
            # tile width on first use and retain the BLAS result on mismatch.
            proposal = np.empty_like(out)
            probe = _z_probe(v.shape)
            packed.project(probe,proposal)
            self._numpy_project(probe,skip,out)
            if not np.array_equal(proposal,out):
                self.projector = None
                return self._numpy_project(v,skip,out)
            del probe
            packed.project(v,proposal)
            self._numpy_project(v,skip,out)
            if np.array_equal(proposal,out):
                packed.verified.add(len(v))
            else:
                self.projector = None
            return out
        return self._numpy_project(v,skip,out)

    def _numpy_project(self, v, skip, out):
        for rows,sections in self.ops:
            if not sections:
                if not skip:
                    out[rows] = 0.
                continue
            if skip:
                rows = slice(rows.start-skip, rows.stop-skip)
            region,matrix = sections[0]
            np.matmul(matrix,v[:,region].T,out=out[rows])
            for region,matrix in sections[1:]:
                out[rows] += matrix@v[:,region].T
        return out

    def adjoint(self, packed, skip=0):
        reverse = self.reverse_z
        if (reverse is not None and skip==reverse.skip and packed.ndim==2
                and packed.shape[0]==self.count-skip and 32<=packed.shape[1]<=128
                and packed.dtype==np.float64 and packed.flags.c_contiguous and packed.flags.aligned):
            width = packed.shape[1]
            if width in reverse.verified:
                return reverse.apply(packed,self.nz)
            probe = _z_probe(packed.shape)
            matches = np.array_equal(reverse.apply(probe,self.nz),self._numpy_adjoint(probe,skip))
            del probe
            result = self._numpy_adjoint(packed,skip)
            if matches and np.array_equal(reverse.apply(packed,self.nz),result):
                reverse.verified.add(width)
            else:
                self.reverse_z = None
            return result
        return self._numpy_adjoint(packed,skip)

    def _numpy_adjoint(self, packed, skip):
        # Accumulate full contiguous rows. The inner reduction still uses
        # the original order of products, sections and primitive blocks.
        out = np.zeros((self.nz,packed.shape[1]))
        for rows,sections in self.ops:
            if skip:
                rows = slice(rows.start-skip, rows.stop-skip)
            for region,matrix in sections:
                out[region] += matrix.T@packed[rows]
        return out.T


def _z_probe(shape):
    """Use local signed data so that a zero first tile cannot certify a kernel."""
    return np.random.Generator(np.random.PCG64(0xA37E79)).uniform(-1.,1.,shape)


class _AdjointZ:
    """Prepack transposed z intervals, keeping the BLAS block sum order."""
    def __init__(self, panels, kernel, skip):
        self.kernel = kernel
        self.skip = skip
        self.verified = set()
        tasks = []
        # Interleave eight adjacent grid values. Only an interval's last
        # block can add to the final result. Earlier blocks use scratch.
        self.data = np.empty(self.elements(panels))
        pos = 0
        for rows,sections in panels.ops:
            for region,matrix in sections:
                count,nz = matrix.shape
                width = (nz+7)&~7
                offset = 0
                while offset<count:
                    remaining = count-offset
                    k = 128 if remaining>=256 else ((remaining//2+7)&~7 if remaining>128 else remaining)
                    dst = self.data[pos:pos+k*width].reshape(-1,k,8)
                    part = matrix[offset:offset+k]
                    dst[:nz//8] = part[:,:nz//8*8].reshape(k,-1,8).transpose(1,0,2)
                    if nz%8:
                        dst[-1,:,:nz%8] = part[:,-(nz%8):]
                        dst[-1,:,nz%8:] = 0.
                    tasks.append((region.start,nz,rows.start-skip+offset,k,int(offset>0),
                                  int(k==remaining)))
                    offset += k
                    pos += k*width
        self.tasks = np.asarray(tasks,dtype=np.int32)

    @staticmethod
    def elements(panels):
        return sum(len(a)*((a.shape[1]+7)&~7) for _,secs in panels.ops for _,a in secs)

    def apply(self, packed, nz):
        width = packed.shape[1]
        out = np.zeros((nz,width))
        # Each reduction block has at most 128 rows. The last group of
        # columns needs separate padding even for a short output tile.
        scratch = np.empty(nz*width+128*((width+3)&~3))
        self.kernel(len(self.tasks),width,nz,self.tasks.ctypes.data,self.data.ctypes.data,
                    packed.ctypes.data,out.ctypes.data,scratch.ctypes.data)
        return out.T


class _PackedZ:
    """Interleave fixed z products once, then pack only the changing tile."""
    def __init__(self, panels, kernel, skip):
        self.kernel = kernel
        self.skip = skip
        self.verified = set()
        tasks, self.extras = [], []
        # Fill the final interleaved table directly. The secondary wide
        # intervals handled by BLAS are not part of the packed operand.
        elements = 0
        for _,sections in panels.ops:
            for i,(_,matrix) in enumerate(sections):
                count,k = matrix.shape
                if i and k>128:
                    break
                elements += ((count+7)&~7)*k
        self.data = np.empty(elements)
        pos = 0
        for rows,sections in panels.ops:
            a = rows.start-skip
            for i,(region,matrix) in enumerate(sections):
                count,k = matrix.shape
                # Preserve the reference BLAS block sums and add subsequent
                # intervals in order. Do not distribute an addition over a split.
                if i and k>128:
                    self.extras.append((slice(a,a+count),sections[i:]))
                    break
                block = (k//2+7)&~7 if k>128 else k
                for t in range(0,k,block):
                    part = matrix[:,t:t+block]
                    width = part.shape[1]
                    tasks.append((a,count,region.start+t,width,int(i>0 or t>0)))
                    stop = pos + ((count+7)&~7)*width
                    chunk = self.data[pos:stop].reshape(-1,width,8)
                    chunk.transpose(0,2,1)[:count//8] = part[:count//8*8].reshape(-1,8,width)
                    if count%8:
                        chunk[-1,:,:count%8] = part[-(count%8):].T
                        chunk[-1,:,count%8:] = 0.
                    pos = stop
        self.tasks = np.asarray(tasks,dtype=np.int32)

    def project(self, v, out):
        n,nz = v.shape
        panel = np.empty(((n+3)//4,nz,4))
        panel.transpose(0,2,1)[:n//4] = v[:n//4*4].reshape(-1,4,nz)
        if n%4:
            panel[-1,:,:n%4] = v[-(n%4):].T
            panel[-1,:,n%4:] = 0.
        self.kernel(len(self.tasks),n,nz,self.tasks.ctypes.data,self.data.ctypes.data,
                    panel.ctypes.data,out.ctypes.data)
        for rows,sections in self.extras:
            for region,matrix in sections:
                out[rows] += matrix@v[:,region].T


def _roundoff_groups(z):
    """Match directly to an earlier retained sample, never via transitive closure."""
    n = len(z)
    keep = []
    inv = np.empty(n, dtype=np.int32)
    peaks = np.max(np.abs(z),axis=1)
    worst = 0.
    for i,peak in enumerate(peaks):
        if keep and np.isfinite(peak) and peak>=np.finfo(float).tiny:
            # A cheap peak test rejects incompatible functions first. Verify
            # every sample of each candidate, without rounding coordinates.
            scale = np.minimum(peaks[keep],peak)
            cand = np.flatnonzero(abs(peaks[keep]-peak)<=32*np.finfo(float).eps*scale)
            if cand.size:
                d = np.max(abs(z[[keep[j] for j in cand]]-z[i]),axis=1)
                ok = np.flatnonzero((scale[cand]>0.) & (d<=32*np.finfo(float).eps*scale[cand]))
                if ok.size:
                    j = ok[0]
                    inv[i] = cand[j]
                    worst = max(worst,float(d[j]/scale[cand[j]]))
                    continue
        inv[i] = len(keep)
        keep.append(i)
    return np.array(keep,dtype=np.int32),inv,worst


def _panel_plan(zz,z,inv,storage,*,keep_distinct=False):
    """Keep the original table for the final update. Compact only the trial basis."""
    m = len(z)
    if keep_distinct:
        # Tight SCF can still exploit spatial locality. Do not identify
        # nearly equal vectors, or use a mask derived from a coarser table.
        # The original ordering and all m*(m+1)/2 products remain available.
        i,j = np.tril_indices(m)
        peaks = np.max(np.abs(z),axis=1)
        p = ZPanels(zz,m,scale=peaks[i]*peaks[j])
        p.m,p.inv,p.factorError = m,inv,0.
        return p
    keep,keys,error = _roundoff_groups(z)
    count = len(keep)*(len(keep)+1)//2
    # The 36 MiB reserved for contraction buffers are not in use during
    # construction. Allow for both copies and 4 MiB of index temporaries.
    if len(keep)*20<=m*19 and storage-(36<<20)-zz.nbytes+16*count*zz.shape[1]<=(96<<20):
        i,j = np.tril_indices(len(keep))
        rows = keep[i]*(keep[i]+1)//2+keep[j]
        peaks = np.max(np.abs(z[keep]),axis=1)
        # Spend only a small fraction of an already measured trial mismatch.
        # Keep the original eps² threshold for unmerged or exact factors.
        eps = np.finfo(float).eps
        allowance = max(eps**2,min(eps/128,error/2048,(32*eps-error)/4))
        p = ZPanels(zz[rows],len(keep),scale=peaks[i]*peaks[j],bound=allowance)
        if p.ops:
            p.inv = np.ascontiguousarray(keys[inv])
            p.m = len(keep)
            p.factorError = error
            p.fraction *= count/len(zz)
            return p
    p = ZPanels(zz,m)
    p.m,p.inv,p.factorError = m,inv,0.
    return p


def _pair_table(z, order):
    m,nz = z.shape
    table = np.empty((m*(m+1)//2,nz),order=order)
    for i in range(m):
        lo = i*(i+1)//2
        np.multiply(z[:i+1], z[i], out=table[lo:lo+i+1])
    return table


def _rust_tiles(ax, data, out, *, density):
    """Bounded independent y tiles. Reduce potential tiles in grid order."""
    import os
    lib = os.environ.get('AETHER_RUST_LIBRARY')
    n,rank = ax.packed_inv.shape
    if not lib:
        return False
    import ctypes
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor
    workers = int(os.environ.get('AETHER_RUST_THREADS', '1'))
    if not 1 <= workers <= (os.cpu_count() or 1):
        raise ValueError('AETHER_RUST_THREADS must fit the CPU count')
    if not os.path.isabs(lib):
        raise ValueError('AETHER_RUST_LIBRARY must be an absolute path')
    if workers > 1:
        from pyscf import lib as pyscf_lib
        if pyscf_lib.num_threads() > 1 or os.environ.get('OPENBLAS_NUM_THREADS') != '1':
            raise ValueError('Set PySCF and BLAS threads to 1 for parallel Rust projection')
    dll = ctypes.CDLL(lib)
    size_t,ptr = ctypes.c_size_t,ctypes.c_void_p
    potential = dll.aether_rust_axial_v1
    potential.argtypes = [size_t]*6 + [ptr]*5
    adjoint = dll.aether_rust_density_v1
    adjoint.argtypes = [size_t]*4 + [ptr]*5 + [ctypes.c_double]
    potential.restype = adjoint.restype = ctypes.c_int
    plan = ax.panels if ax.screen else None
    skip = ax._empty_prefix() if plan is not None else 0
    nz = ax.z.shape[0]
    if plan is None:
        m,inv,count = ax.m,ax.packed_inv,len(ax.zz)
        if ax.zz.shape != (m*(m+1)//2,nz) or ax.zz.dtype != np.float64:
            raise ValueError('Invalid full axial triangle')
    else:
        m,inv,count = plan.m,plan.inv,plan.count-skip
    if (inv.dtype != np.int32 or not inv.flags.c_contiguous or inv.shape != (n,rank)
            or inv.min()<0 or inv.max()>=m or data.dtype != np.float64
            or (density and (not data.flags.c_contiguous or data.shape != (n,n)))):
        raise ValueError('Inconsistent axial plan')
    def tile(item,slot):
        sl,size,vals = item
        scratch,grouped,buf,ranges,block = slot
        if (not vals.flags.c_contiguous or vals.size != n*rank*size
                or vals.dtype != np.float64 or not 0 < size <= ax.rows):
            raise ValueError('Inconsistent axial tile')
        packed = buf[:count*size].reshape(count,size)
        index,weights = inv.ctypes.data,vals.ctypes.data
        tmp,k = scratch.ctypes.data,packed.ctypes.data
        if density:
            packed.fill(0.)
            if plan is not None:
                ax._ranged(True,(n,m,rank,size,index,weights,data.ctypes.data,tmp,k),skip,grouped,ranges)
                out[sl] = plan.adjoint(packed,skip).ravel()
            else:
                if adjoint(n,m,rank,size,index,weights,data.ctypes.data,tmp,k,0.):
                    raise ValueError('Rust density indices rejected')
                out[sl] = (packed.T @ ax.zz).ravel()[:sl.stop-sl.start]
            return
        v = data[sl].reshape(size,nz)
        # A slot is recycled only after its result has been reduced, in
        # input order. Reuse one private matrix per lane instead of per tile.
        block.fill(0.)
        if plan is not None:
            plan.project(v,skip,packed)
            ax._ranged(False,(n,m,rank,size,index,weights,k,tmp,block.ctypes.data),skip,grouped,ranges)
        else:
            np.matmul(ax.zz,v.T,out=packed)
            if potential(n,m,rank,size,0,n,index,weights,k,tmp,block.ctypes.data):
                raise ValueError('Rust potential indices rejected')
        return block

    def collect(result):
        if not density:
            np.add(out,result,out=out)
    # Keep the original first-use validation of each packed BLAS shape
    # serial. Subsequently all shared inputs, including the plans, are read-only.
    tiles = ax._tiles(ax.rows,native=True,align=density and plan is None)
    # primitive_ranges writes the index list each time. Only the cutoff is shared.
    def ranges_for_slot():
        return None if ax.ranges is None else (ax.ranges[0],np.empty_like(ax.ranges[1]))
    slots = [(*ax._scratch(m,skip),np.empty(count*ax.rows),ranges_for_slot(),
              None if density else np.empty((n,n)))
             for _ in range(workers)]
    if plan is not None:
        for _ in range(math.ceil(ax.raw.grid[1]/ax.rows)):
            collect(tile(next(tiles),slots[0]))
    if workers == 1:
        for item in tiles:
            collect(tile(item,slots[0]))
    else:
        pending = deque()
        with ThreadPoolExecutor(workers) as pool:
            for i,item in enumerate(tiles):
                if len(pending) == workers:
                    collect(pending.popleft().result())
                pending.append(pool.submit(tile,item,slots[i%workers]))
            for future in pending:
                collect(future.result())
    ax.rust_calls = getattr(ax,'rust_calls',0)+1
    ax.rust_workers = workers
    return True


class Axial:
    """A(z,μ) = Z(z,a) L(a,μ) for each x,y. L has rank terms per AO.

    The full evaluation shares only identical real z vectors. Trials
    may combine factors within a measured FP64 roundoff tolerance.
    Potential and density use the same map, including repeated indices.
    """
    def __init__(self, raw, z, inv, kernel, *, keep_distinct=False):
        self.raw = raw
        self.z = np.ascontiguousarray(z.T)
        m, nz = z.shape
        self.m = m
        n = raw.nb
        self.inv = np.ascontiguousarray(inv.reshape(n,-1), dtype=np.int32)
        self.native = kernel
        self.panels = None
        self._screen = False
        self._trial_vectors = None
        self.ranges = None
        self.mappings = {}
        self._z_batch = {}
        pairs = m*(m+1)//2
        if kernel is not None:
            # Visit the largest sets of identical z indices first. For the
            # lower triangle of L.T K L this postpones introducing new rows
            # of K L. Only the two packed maps use the permutation.
            _, groups, counts = np.unique(self.inv, axis=0, return_inverse=True,
                                           return_counts=True)
            priority = np.argsort(np.argsort(-counts, kind='stable'))
            self.order = np.argsort(priority[groups.ravel()], kind='stable')
            self.undo = np.argsort(self.order)
            _, first, indices = np.unique(self.inv[self.order].ravel(), return_index=True,
                                           return_inverse=True)
            perm = np.argsort(first)
            z = z[perm]
            self.packed_inv = np.ascontiguousarray(np.argsort(perm)[indices].reshape(n,-1),
                                                    dtype=np.int32)
        # Large native tiles repeatedly read the full z table by columns.
        self.zz = _pair_table(z, 'F' if kernel is not None and pairs>=512 else 'C')
        if kernel is None:
            a = np.arange(m, dtype=np.int32)
            hi = np.maximum(a[:,None],a)
            self.pair = (hi*(hi+1)//2 + np.minimum(a[:,None],a)).ravel()
            work = 2*m*n + m*m + pairs + 6*self.inv.size
        else:
            work = pairs + m + 2*self.inv.size
        self.rows = min(raw.grid[1], (24 << 20)//(8*work))
        if kernel is not None:
            # Keep each update in cache and avoid very short final tiles.
            self.rows = min(128,self.rows)
            # Reserve space for full and grouped products and the work
            # buffers. Tight trials may trade the full table for a pack.
            reserve = (raw.x.nbytes+raw.y.nbytes+raw.z.nbytes+self.z.nbytes+
                       2*self.zz.nbytes+4*n*n*8+(36<<20))
            if (getattr(kernel,'mapped',None) is not None and reserve <= (100<<20)
                    and nz>=96 and pairs>=512):
                panels = _panel_plan(self.zz,z,self.packed_inv,reserve,keep_distinct=keep_distinct)
                if panels.ops:
                    self.panels = panels
                    if getattr(kernel,'ranged',None) is not None and len(raw.x):
                        # Bound each primitive's dropped x*y samples relative
                        # to its maximum on this rank. Reuse the same spans in
                        # the adjoint, even when columns and terms repeat.
                        sx = np.maximum(raw.x.max(axis=0),-raw.x.min(axis=0))
                        sy = np.maximum(raw.y.max(axis=1),-raw.y.min(axis=1))
                        with np.errstate(over='ignore',under='ignore'):
                            tol = (sx*sy)[self.order]*(panels.allowance/(4*nz))
                        tol[~np.isfinite(tol)|(tol<np.finfo(float).tiny)] = 0.
                        # Avoid the range scan on diffuse or dense tiles.
                        cutoff = sx*(panels.allowance/(4*nz))
                        if np.count_nonzero(abs(raw.x)<=cutoff) > raw.x.size//8:
                            self.ranges = (np.ascontiguousarray(tol),np.empty(n+1+4*self.inv.size,dtype=np.int32))

                    project = getattr(kernel,'project',None)
                    if (project is not None and 96<=nz<=256 and self.rows>=64
                            and 0<self._empty_prefix()<pairs):
                        # Replace the full second table allowance with actual
                        # panels plus padded storage and a first-use check tile.
                        size = sum(mat.nbytes for _,secs in panels.ops for _,mat in secs)
                        upper = size + len(panels.ops)*7*nz*8
                        skip = self._empty_prefix()
                        # Allow for the first-use reference output and boolean
                        # comparison, and for matmul temporaries on split rows.
                        width = self.rows
                        tile = (panels.count-skip)*width
                        extra = max((len(a)*width*8 for _,secs in panels.ops for _,a in secs[1:]),default=0)
                        checks = 8*tile+max(tile,extra,width*nz*8)+width*nz*8
                        available = (100<<20)-reserve+self.zz.nbytes-size
                        if upper+max(upper,checks)<=available:
                            panels.projector = _PackedZ(panels,project,skip)
                            reverse = getattr(kernel,'reverse_z',None)
                            adj_checks = 8*tile+8*width*(2*nz+128)
                            budget = available-panels.projector.data.nbytes-panels.projector.tasks.nbytes
                            if (reverse is not None and _AdjointZ.elements(panels)*8+
                                    max(checks,adj_checks)+(64<<10)<=budget):
                                panels.reverse_z = _AdjointZ(panels,reverse,skip)
                        elif keep_distinct and getattr(kernel,'reverse_z',None) is not None:
                            # Tight trials can require larger packs than will fit
                            # alongside the full table. Retain the permuted z
                            # vectors instead and rebuild the exact triangle
                            # before *any* unscreened evaluation. The forward
                            # pack stays resident, the reverse pack is temporary.
                            reverse_bytes = _AdjointZ.elements(panels)*8
                            trial = available+self.zz.nbytes-z.nbytes
                            full = available-z.nbytes
                            extra_check = max(checks,8*tile+8*width*(2*nz+128))
                            # Include the packed schedules and temporary
                            # allocations during verification.
                            if (upper+(512<<10)<=full and
                                    upper+reverse_bytes+extra_check+(512<<10)<=trial):
                                self._trial_vectors = z
                                self._new_projector = True

    @property
    def screen(self):
        return self._screen

    @screen.setter
    def screen(self, enabled):
        enabled = bool(enabled)
        if enabled == self._screen:
            return
        if self._trial_vectors is not None:
            p = self.panels
            if enabled:
                skip = self._empty_prefix()
                # Other ranks may have disabled range screening after
                # planning. A packed projection requires a nonempty skip.
                if not skip:
                    self._trial_vectors = None
                else:
                    self.zz = None
                    try:
                        if self._new_projector:
                            p.projector = _PackedZ(p,self.native.project,skip)
                            self._new_projector = False
                        p.reverse_z = _AdjointZ(p,self.native.reverse_z,skip)
                    except MemoryError:
                        # The reference panel products are still available.
                        p.projector = p.reverse_z = None
            else:
                # A failed probe disables that direction for the whole solve.
                # The forward pack fits beside the full table by itself.
                retry = p.reverse_z is not None
                p.reverse_z = None
                try:
                    self.zz = _pair_table(self._trial_vectors,'F')
                except MemoryError:
                    p.projector = None
                    retry = False
                    self.zz = _pair_table(self._trial_vectors,'F')
                if not retry:
                    self._trial_vectors = None
        self._screen = enabled

    def _mapping(self, size):
        if size in self.mappings:
            return self.mappings[size]
        m, (n,r) = self.m, self.inv.shape
        # The same primitive order is used for L, its transpose and
        # the concatenation of all transposes within one row tile.
        back = (self.inv[None] + np.arange(size,dtype=np.int32)[:,None,None]*m).ravel()
        idx = np.argsort(back, kind='stable').astype(np.int32)
        col = idx//r % n
        ptr = np.empty(m*size+1,dtype=np.int32)
        ptr[0] = 0
        np.cumsum(np.bincount(back,minlength=m*size),out=ptr[1:])
        mapping = (idx, col, ptr)
        if self.native is None:
            trans = back.reshape(size,n,r).transpose(1,0,2).reshape(-1)
            row = np.arange(n*size+1,dtype=np.int32)*r
            mapping += (back,row,trans,row[::size].copy())
        if len(self.mappings) >= 6:
            self.mappings.clear()
        self.mappings[size] = mapping
        return mapping

    def _tiles(self, batch, native=False, align=False):
        _, ny, nz = self.raw.grid
        # Pack each y interval once per pass in the native reduction order.
        # Limit the extra storage to a single plane of primitive factors.
        ordered = None
        if native and len(self.raw.x)>1 and self.raw.y.nbytes <= 4<<20:
            if getattr(self,'_ordered_batch',None)!=batch:
                self._ordered_y = [np.ascontiguousarray(
                    self.raw.y[self.order,j:j+batch,:].transpose(0,2,1))
                    for j in range(0,ny,batch)]
                self._ordered_batch=batch
            ordered=self._ordered_y
        for i,x in enumerate(self.raw.x):
            if native:
                x=x[self.order,:,None]
            for j in range(0,ny,batch):
                self.raw.check()
                size = min(batch,ny-j)
                y = self.raw.y[:,j:j+size,:]
                width = size
                if native:
                    # For a nearly aligned tail use the spare lanes in this
                    # tile. Zero lanes contribute neither density nor potential.
                    # Retain the actual grid slice for all input and output.
                    yz=ordered[j//batch] if ordered is not None else y[self.order].transpose(0,2,1)
                    rounded = (size+7)&~7
                    if align and size >= 32 and size < rounded <= min(size+3,batch):
                        width = rounded
                        weights = np.zeros((*x.shape[:2],width))
                        np.multiply(x,yz,out=weights[:,:,:size])
                    else:
                        weights = np.multiply(x, yz, order='C')
                else:
                    weights = np.multiply(x[None], y.transpose(1,0,2), order='C')
                start = (i*ny+j)*nz
                yield slice(start,start+size*nz), width, weights.ravel()
                del weights

    def _density_matrices(self, rows):
        """Yield L for immediate multiplication. A complete plane reuses its CSR."""
        from scipy.sparse import csr_matrix
        n = self.inv.shape[0]
        _,ny,nz = self.raw.grid
        if rows == ny and len(self.raw.x) > 1:
            # Each y has the same stable ordering of (orbital,primitive).
            # Permute the y factors once, then write directly to the CSR data.
            idx,col,ptr = self._mapping(ny)[:3]
            order = idx[:self.inv.size]
            ao,r = np.divmod(order,self.inv.shape[1])
            y = np.ascontiguousarray(self.raw.y[ao,:,r].T)
            mat = csr_matrix((np.empty(len(idx)),col,ptr),shape=(ny*self.m,n))
            data = mat.data.reshape(ny,-1)
            for i,x in enumerate(self.raw.x):
                self.raw.check()
                np.multiply(x.ravel()[order],y,out=data)
                yield slice(i*ny*nz,(i+1)*ny*nz),ny,mat
            return
        for sl,size,vals in self._tiles(rows):
            idx,col,ptr = self._mapping(size)[:3]
            yield sl,size,csr_matrix((vals[idx],col,ptr),shape=(size*self.m,n))

    def _project_z(self, tmp):
        """Batch narrow orbital panels only when this BLAS preserves FP64 bits."""
        size,m,width = tmp.shape
        nz = len(self.z)
        # Allow both packed inputs and a reference output on the first tile.
        work = 8*size*(2*(m+nz)*width+6*self.inv.size)
        if (tmp.dtype != np.float64 or size < 16 or width % 8 or not 8 <= width <= 32
                or work > 16 << 20):
            return self.z @ tmp
        key = (size,width)
        enabled = self._z_batch.get(key)
        if enabled is False:
            return self.z @ tmp
        cols = tmp.transpose(1,0,2).reshape(m,size*width)
        wide = (self.z @ cols).reshape(nz,size,width).transpose(1,0,2)
        if enabled is None:
            ref = self.z @ tmp
            if not np.array_equal(ref.view(np.uint64),wide.view(np.uint64)):
                self._z_batch[key] = False
            elif np.any(ref):
                self._z_batch[key] = True
            return ref
        return wide

    def _lc_plane(self, c, rows):
        """Fuse stable CSR construction and projection into BLAS-ready columns.

        Only use the eight-column shape measured on a complete y plane.
        A comparison against the original path gates each new projection plan.
        """
        import os
        ny,nz = self.raw.grid[1:]
        n,r = self.inv.shape
        m = self.m
        if (self.native is None or c.shape != (n,8) or rows != ny or ny < 16
                or c.dtype != np.float64 or not c.flags.aligned or not c.flags.c_contiguous
                or len(self.raw.x) < 2 or self._z_batch.get((ny,8)) is False
                or getattr(self,'_lc',None) is False
                or os.environ.get('AETHER_RUST_LC','auto') == 'off'
                or os.environ.get('AETHER_RUST','').lower() in ('0','false','off')):
            return None
        lib = os.environ.get('AETHER_RUST_LIBRARY')
        if not lib or not os.path.isabs(lib):
            return None
        import ctypes
        if not hasattr(self,'_lc') or self._lc[0] != lib:
            self._lc = False
            x,y = self.raw.x,self.raw.y
            if (x.shape != (len(x),n,r) or y.shape != (n,ny,r)
                    or x.dtype != np.float64 or y.dtype != np.float64
                    or x.nbytes + y.nbytes > 2 << 20 or n*r >= (1 << 31)
                    or 8*ny*(m+nz)*8 > 8 << 20
                    or not (0 <= self.inv.min() and self.inv.max() < m)):
                return None
            try:
                fn = ctypes.CDLL(lib).aether_lc_plane_v1
            except (OSError,AttributeError):
                return None
            fn.argtypes = [ctypes.c_size_t]*5+[ctypes.c_void_p]*6
            fn.restype = ctypes.c_int
            idx,col,ptr = self._mapping(1)[:3]
            ao,primitive = np.divmod(idx,r)
            if (ptr.size != m+1 or np.any(np.diff(ptr)<=0)
                    or col.dtype != np.int32 or ptr.dtype != np.int32):
                return None
            self._lc = (lib, fn, np.ascontiguousarray(ptr), np.ascontiguousarray(col),
                        np.ascontiguousarray(x.reshape(len(x),-1)[:,idx]),
                        np.ascontiguousarray(y[ao,:,primitive]))
            self._lc_checked = False
        _, fn, ptr, col, xs, ys = self._lc
        tmp = np.empty((m,ny*8))
        buf = np.empty((nz,ny*8))
        out = np.empty((len(xs),ny,nz))
        args = n,m,ny,8,n*r,ptr.ctypes.data,col.ctypes.data
        xp,yp,cp,tp = xs.ctypes.data,ys.ctypes.data,c.ctypes.data,tmp.ctypes.data
        view = buf.reshape(nz,ny,8)
        for i in range(len(xs)):
            self.raw.check()
            if fn(*args,xp+i*xs.strides[0],yp,cp,tp):
                self._lc = False
                return None
            np.matmul(self.z,tmp,out=buf)
            np.einsum('ijk,ijk->ji',view,view,out=out[i])
            out[i] *= 2
            if not self._lc_checked:
                _,_,mat = next(self._density_matrices(rows))
                reference = (mat@c).reshape(ny,m,8)
                ao = self._project_z(reference).reshape(-1,8)
                rho = 2*np.einsum('ij,ij->i',ao,ao)
                if (self._z_batch.get((ny,8)) is not True or not np.any(rho)
                        or not np.array_equal(rho.view(np.uint64),out[i].ravel().view(np.uint64))):
                    self._lc = False
                    return None
                self._lc_checked = True
        return out.ravel()

    def density(self, c, full=None, occupied=None):
        """Apply L to the orbital coefficients before building grid rows."""
        c = np.ascontiguousarray(c)
        _,width = c.shape
        m = self.m
        rows = min(self.raw.grid[1], (16 << 20)//(8*((m+self.z.shape[0])*width+6*self.inv.size)))
        if width == 8:
            fast = self._lc_plane(c,rows)
            if fast is not None:
                if full is not None:
                    np.subtract(full,fast,out=fast)
                    direct = None
                    step = self.raw.grid[1]*self.raw.grid[2]
                    for start in range(0,len(fast),step):
                        sl = slice(start,start+step)
                        tiny = np.flatnonzero(fast[sl] < 1e-8*full[sl])
                        if tiny.size:
                            if direct is None:
                                direct = occupied()
                            self._repair(fast,start+tiny,direct)
                return fast
        out = np.empty(self.raw.stop-self.raw.start)
        direct = None
        for sl,size,mat in self._density_matrices(rows):
            tmp = (mat@c).reshape(size,m,width)
            ao = self._project_z(tmp).reshape(-1,width)
            out[sl] = 2*np.einsum('ij,ij->i',ao,ao)
            del tmp,ao,mat
            if full is not None:
                out[sl] = full[sl]-out[sl]
                # Evaluate only cancellation-prone rows from occupied orbitals.
                tiny = np.flatnonzero(out[sl] < 1e-8*full[sl])
                if tiny.size:
                    if direct is None:
                        direct = occupied()
                    self._repair(out, sl.start+tiny, direct)
        return out

    def use_adjoint(self, width):
        # Compare the z-pair GEMM and two triangular primitive passes with
        # direct projection of the smaller set of occupied/virtual orbitals.
        n,r = self.inv.shape
        nz = self.z.shape[0]
        return (getattr(self.native,'density',None) is not None
                and self.m*(self.m+1)//2*nz + n*r*(n+self.m) < self.m*nz*width)

    def density_bound(self, transform):
        """Bound the full density using absolute primitive contributions.

        2 ||A T||² <= 2 ||T||_1 ||T||_inf rank sum_{i,r} (L_ir Z_ir)².
        Used only to flag rows for direct evaluation, never as density.
        """
        _,r = self.inv.shape
        z2 = self.z.T**2
        scale = 2*r*np.linalg.norm(transform,1)*np.linalg.norm(transform,np.inf)
        bound = np.empty(self.raw.stop-self.raw.start)
        for sl,size,vals in self._tiles(self.rows):
            keys = self.inv.ravel() + self.m*np.arange(size,dtype=np.int32)[:,None]
            weights = np.bincount(keys.ravel(),weights=vals*vals,minlength=size*self.m)
            bound[sl] = (scale*(weights.reshape(size,self.m) @ z2)).ravel()
        return bound

    def occupied_density(self, c, bound):
        out = self._adjoint_density(c)
        # Re-evaluate any cancellation-prone rows as squared orbital norms.
        for start in range(0,len(out),65536):
            self.raw.check()
            sl = slice(start,start+65536)
            tiny = np.flatnonzero(out[sl] <= 1e-8*bound[sl])
            if tiny.size:
                self._repair(out,start+tiny,c)
        return out

    def _empty_prefix(self):
        # The zero support mask sorts first. Older kernels and the v2
        # fallback still require the complete triangle, including its zeros.
        if self.ranges is None or getattr(self.native,'sparse',None) is None:
            return 0
        rows,sections = self.panels.ops[0]
        return int(rows.stop) if not sections else 0

    def _scratch(self, width, skip):
        # Each grouped ABI needs one z work array per lane.
        # Keep scratch allocation and the selected function together.
        if skip:
            for name,lanes in (('triple',3),('paired',2)):
                fn=getattr(self.native.sparse,name,None)
                if fn is not None:
                    return np.empty((width*lanes,self.rows)),fn
        return np.empty((width,self.rows)),None

    def _ranged(self, density, args, skip=0, grouped=None, ranges=None):
        fn = self.native.mapped if self.ranges is None else self.native.ranged
        if skip:
            fn = grouped if grouped is not None else self.native.sparse
        if density:
            fn = fn.density
        if ranges is None: ranges = self.ranges
        extra = () if ranges is None else tuple(a.ctypes.data for a in ranges)
        if skip:
            extra += (skip,)
        fn(*args,self.panels.layout.ctypes.data,*extra)

    def _adjoint_density(self, c):
        """Apply the adjoint potential map to a symmetric AO density."""
        n,r = self.inv.shape
        plan = self.panels if self.screen else None
        width,indices,count = (plan.m,plan.inv,plan.count) if plan is not None else (self.m,self.packed_inv,len(self.zz))
        out = np.empty(self.raw.stop-self.raw.start)
        # The native adjoint reads double*, including for float32 inputs.
        if np.iscomplexobj(c) or c.ndim!=2 or c.shape[0]!=n:
            raise ValueError('Expected a real Gamma coefficient matrix with one row per AO')
        ordered = np.asarray(c[self.order],dtype=np.float64)
        dm = np.ascontiguousarray(2*(ordered @ ordered.T))
        if _rust_tiles(self,dm,out,density=True):
            return out
        # Reuse the packed triangle, with a contiguous short view for
        # the last tile. It must start at zero for each adjoint sum.
        skip = self._empty_prefix() if plan is not None else 0
        scratch,grouped = self._scratch(width,skip)
        buffer = np.empty((count-skip)*self.rows)
        for sl,size,vals in self._tiles(self.rows,native=True,align=plan is None):
            packed = buffer[:(count-skip)*size].reshape(count-skip,size)
            packed.fill(0.)
            args = (n,width,r,size,indices.ctypes.data,vals.ctypes.data,
                    dm.ctypes.data,scratch.ctypes.data,packed.ctypes.data)
            if self.screen and self.panels is not None:
                self._ranged(True,args,skip,grouped)
                out[sl] = self.panels.adjoint(packed,skip).ravel()
            else:
                self.native.density(*args)
                out[sl] = (packed.T @ self.zz).ravel()[:sl.stop-sl.start]
            del packed
        return out

    def _repair(self, out, points, direct):
        raw = self.raw
        _,ny,nz = raw.grid
        batch = max(1,(8 << 20)//(8*(4*self.inv.size+raw.nb+direct.shape[1])))
        for first in range(0,len(points),batch):
            block = points[first:first+batch]
            xy,z = np.divmod(block,nz)
            i,j = np.divmod(xy,ny)
            a = np.einsum('qnr,qnr->qn',raw.x[i]*raw.y[:,j,:].transpose(1,0,2),
                          raw.z[:,:,z].transpose(2,0,1))
            p = a@direct
            out[block] = 2*np.einsum('ij,ij->i',p,p)

    def potential(self, values):
        """Sum L.T (Z.T diag(values) Z) L using the signed grid weights."""
        from scipy.sparse import csr_matrix
        n,r = self.inv.shape
        m = self.m
        nz = self.z.shape[0]
        if values.shape != (self.raw.stop-self.raw.start,) or values.dtype != np.float64:
            raise ValueError('Expected one FP64 weight per local grid point')
        out = np.zeros((n,n))
        if self.native is not None:
            plan = self.panels if self.screen else None
            if _rust_tiles(self,values,out,density=False):
                lower = np.tril_indices(n,-1)
                out[lower[::-1]] = out[lower]
                return out[np.ix_(self.undo,self.undo)]
            skip = self._empty_prefix() if plan is not None else 0
            scratch,grouped = self._scratch(plan.m if plan is not None else m,skip)
            count = len(self.zz) if plan is None else plan.count-skip
            buffer = np.empty(count*self.rows)
            # Preserve the operator's y reduction order, even on a short tile.
            for sl,size,vals in self._tiles(self.rows,native=True):
                v = values[sl].reshape(size,nz)
                if plan is not None:
                    k = plan.project(v,skip,buffer[:count*size].reshape(count,size))
                    args = (n,self.panels.m,r,size,self.panels.inv.ctypes.data,vals.ctypes.data,
                            k.ctypes.data,scratch.ctypes.data,out.ctypes.data)
                    self._ranged(False,args,skip,grouped)
                else:
                    k = buffer[:len(self.zz)*size].reshape(len(self.zz),size)
                    np.matmul(self.zz,v.T,out=k)
                    self.native(n,m,r,size,self.packed_inv.ctypes.data,vals.ctypes.data,
                                k.ctypes.data,scratch.ctypes.data,out.ctypes.data)
                del k
            lower = np.tril_indices(n,-1)
            out[lower[::-1]] = out[lower]
            return out[np.ix_(self.undo,self.undo)]
        for sl,size,vals in self._tiles(self.rows):
            back,row,trans,ptr = self._mapping(size)[3:]
            lt = csr_matrix((vals,back,row),shape=(size*n,size*m))
            k = values[sl].reshape(size,nz)@self.zz.T
            k = np.take(k,self.pair,axis=1).reshape(size*m,m)
            tmp = (lt@k).reshape(size,n,m)
            del k
            total = csr_matrix((vals.reshape(size,n,r).transpose(1,0,2).reshape(-1),
                                trans,ptr),shape=(n,size*m))
            out += total@tmp.transpose(0,2,1).reshape(size*m,n)
            del tmp,lt,total
        return .5*(out+out.T)
