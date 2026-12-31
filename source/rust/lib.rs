//! FP64 kernels for Aether. No allocation, fast math or change of reduction tree.
//! All pointers refer to disjoint, contiguous, caller-owned arrays.
//! The bindings verify buffer lengths before entering this ABI.
#![no_std]

// Real s and shared-exponent s,p atomic shells on periodic Gamma grids.
// The host supplies the image order, per-block mask and per-shell radius.
// No new spatial cutoff or tolerance. Each image contributes in input order.
#[cfg(not(target_arch = "wasm32"))]
mod periodic_sp {
    // Reduce x to r in [-1/64,1/64] using exactly representable binary
    // grid points. Degree 7 remainder < 9.0e-20. exp(-746) rounds to zero.
    #[inline(always)]
    unsafe fn decay(x: f64, tab: *const f64) -> f64 {
        if !(x < 746.0 && x >= 0.0) { return 0.; }
        let k = (32. * x + 0.5).to_int_unchecked::<u32>();
        let r = (k as f64)*(1./32.) - x;
        let p = 1./6. + r*(1./24. + r*(1./120. + r*(1./720. + r*(1./5040.))));
        *tab.add(k as usize) * (1. + r*(1. + r*(0.5 + r*p)))
    }

    // xyz is [3,n], centers is [images,3], output is zeroed [1 or 4,n].
    // Shell parameters are four exponents then four s and four p weights.
    #[no_mangle]
    pub unsafe extern "C" fn aether_gamma_sp_v1(
        xyz: *const f64, n: usize, centers: *const f64, images: usize,
        params: *const f64, rs: f64, rp: f64, mask: *const u8,
        table: *const f64, out: *mut f64,
    ) -> i32 {
        if xyz.is_null() || centers.is_null() || params.is_null() || mask.is_null()
           || table.is_null() || out.is_null() || n==0 || n>1<<28 || images==0
           || images>1<<20 || !(rs>0. && rp>=0.) {return -1;}
        let mut scratch=core::mem::MaybeUninit::<[f64;56]>::uninit();
        let rr=scratch.as_mut_ptr().cast::<f64>();
        for start in (0..n).step_by(56) {
            let length=(n-start).min(56);
            let read_count = |index| {
                let c=*mask.add((start/56)*2+index) as usize;
                if c==255 {images} else {images.min(c)}
            };
            let sc=read_count(0);
            let pc=if rp>0. { read_count(1) } else {0};
            for m in 0..sc.max(pc) {
                let a=*centers.add(3*m);
                let b=*centers.add(3*m+1);
                let c=*centers.add(3*m+2);
                let mut near=f64::INFINITY;
                for i in 0..length {
                    let j=start+i;
                    let x=*xyz.add(j)-a;
                    let y=*xyz.add(j+n)-b;
                    let z=*xyz.add(j+2*n)-c;
                    let r=x*x+y*y+z*z;
                    *rr.add(i)=r;
                    if r<near {near=r;}
                }
                // Host passes the first squared distance excluded by sqrt.
                let s=m<sc && near<rs;
                let p=m<pc && near<rp;
                if !s && !p {continue;}
                for i in 0..length {
                    let r=*rr.add(i);
                    let e0=decay(r * *params,table);
                    let e1=decay(r * *params.add(1),table);
                    let e2=decay(r * *params.add(2),table);
                    let e3=decay(r * *params.add(3),table);
                    let value = |k| e0 * *params.add(k)+e1 * *params.add(k+1)
                                   +e2 * *params.add(k+2)+e3 * *params.add(k+3);
                    let j=start+i;
                    if s {*out.add(j)+=value(4);}
                    if p {
                        let f=value(8);
                        *out.add(j+n)+=f*(*xyz.add(j)-a);
                        *out.add(j+2*n)+=f*(*xyz.add(j+n)-b);
                        *out.add(j+3*n)+=f*(*xyz.add(j+2*n)-c);
                    }
                }
            }
        }
        0
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod hf101 {
    //! Ordered extrapolation and spin pair transforms for molecular HF.
    //! All buffers are caller-owned and non-overlapping; no reassociation.

    // In-place Coulomb minus half exchange, including the moving-centre
    // suffix. Each sorted AO multiset has just three distinct pairings.
    // All three share the largest AO, even when two addresses coincide.
    #[no_mangle]
    pub unsafe extern "C" fn aether_rhf_s8_v1(
        values: *mut f64, len: usize, n: usize, first: usize,
    ) -> i32 {
        if values.is_null() || n == 0 || first > n || n > 32767 || usize::BITS < 64 {
            return -1;
        }
        let tri = |x: usize| x * (x + 1) / 2;
        if len != tri(tri(n)) { return -2; }
        for a in first..n {
            let ta = tri(a);
            for b in 0..=a {
                let tb = tri(b);
                for k in 0..=b {
                    let u0 = tri(ta + b) + tri(k);
                    let v0 = tri(ta + k) + tb;
                    for l in 0..=k {
                        let u = values.add(u0 + l);
                        let v = values.add(v0 + l);
                        let w = if a == b { v } else { values.add(tri(ta + l) + tb + k) };
                        let (x, y, z) = (*u, *v, *w);
                        *u = x - 0.25 * (y + z);
                        *v = y - 0.25 * (x + z);
                        *w = z - 0.25 * (x + y);
                    }
                }
            }
        }
        0
    }

    // sum_j weights[j] * fock[j], always add in DIIS selection order.
    #[no_mangle]
    pub unsafe extern "C" fn aether_diis_fock_v1(
        rows: *const *const f64, coeff: *const f64, out: *mut f64,
        len: usize, count: usize,
    ) -> i32 {
        if rows.is_null() || coeff.is_null() || out.is_null() || len==0 || count==0 { return -1; }
        for u in 0..count {
            let w=*coeff.add(u);
            let f=*rows.add(u);
            if f.is_null() { return -2; }
            if u==0 {
                for j in 0..len { *out.add(j)=w* *f.add(j); }
            } else {
                for j in 0..len { *out.add(j)+=w* *f.add(j); }
            }
        }
        0
    }

    // Pack alpha/beta densities into weighted total and spin triangular pairs;
    // restore V_alpha and V_beta from charge and exchange in the reverse call.
    #[no_mangle]
    pub unsafe extern "C" fn aether_spin_pair_v1(
        input:*const f64, out:*mut f64, n:usize, unpack:i32
    ) -> i32 {
        if input.is_null() || out.is_null() || n==0 || n>65535 { return -1; }
        let p=n*(n+1)/2;
        let size=n*n;
        if unpack==0 {
            for i in 0..n {
                let start=i*(i+1)/2;
                for j in 0..=i {
                    let a=*input.add(i*n+j);
                    let b=*input.add(size+i*n+j);
                    let scale=if i==j { 1. } else { 2. };
                    *out.add(start+j)=scale*(a+b);
                    *out.add(p+start+j)=scale*(a-b);
                }
            }
        } else {
            for i in 0..n {
                let start=i*(i+1)/2;
                for j in 0..=i {
                    let v=*input.add(start+j);
                    let k=*input.add(p+start+j);
                    // Keep spin as the unit-stride index, like NumPy's packed
                    // lookup. Its layout determines the subsequent energy sum.
                    *out.add(2*(i*n+j))=v-k;
                    *out.add(2*(i*n+j)+1)=v+k;
                    *out.add(2*(j*n+i))=v-k;
                    *out.add(2*(j*n+i)+1)=v+k;
                }
            }
        }
        0
    }
}

// Periodic AO density: compute Z @ (L C) without forming any CSR values.
// The s-th row of the output is a whole plane of width ny*W. Within each
// (z-factor, y, orbital) entry use the same primitive order as stable CSR.
// x and y have already been permuted by the caller into primitive order.
#[cfg(not(target_arch = "wasm32"))]
#[inline(always)]
unsafe fn lc_plane<const W: usize>(
    m: usize, ny: usize, ptr: *const i32, col: *const i32, x: *const f64,
    y: *const f64, c: *const f64, out: *mut f64,
) {
    for z in 0..m {
        let start = *ptr.add(z) as usize;
        let stop = *ptr.add(z + 1) as usize;
        let row = out.add(z * ny * W);
        for j in start..stop {
            let coeff = c.add(*col.add(j) as usize * W);
            let xj = *x.add(j);
            let yj = y.add(j * ny);
            for k in 0..ny {
                let w = xj * *yj.add(k);
                let dst = row.add(k * W);
                for h in 0..W {
                    let acc = if j == start { 0.0 } else { *dst.add(h) };
                    *dst.add(h) = acc + w * *coeff.add(h);
                }
            }
        }
    }
}

// SAFETY: ptr[m+1], col[nnz], x[nnz], y[nnz,ny], c[n,width],
// out[m,ny,width] are disjoint, aligned, contiguous buffers. All factors
// are present. Reject invalid row pointers before touching the output.
#[cfg(not(target_arch = "wasm32"))]
#[no_mangle]
pub unsafe extern "C" fn aether_lc_plane_v1(
    n: usize, m: usize, ny: usize, width: usize, nnz: usize, ptr: *const i32,
    col: *const i32, x: *const f64, y: *const f64, c: *const f64, out: *mut f64,
) -> i32 {
    if n == 0 || m == 0 || ny == 0 || nnz > i32::MAX as usize
        || *ptr != 0 || *ptr.add(m) as usize != nnz
        || (0..m).any(|i| *ptr.add(i) >= *ptr.add(i+1))
        || (0..nnz).any(|i| *col.add(i) as usize >= n) {
        return -1;
    }
    match width {
        8 => lc_plane::<8>(m,ny,ptr,col,x,y,c,out),
        16 => lc_plane::<16>(m,ny,ptr,col,x,y,c,out),
        24 => lc_plane::<24>(m,ny,ptr,col,x,y,c,out),
        32 => lc_plane::<32>(m,ny,ptr,col,x,y,c,out),
        _ => return -2,
    }
    0
}

#[cfg(target_arch = "wasm32")]
mod web_scf;

#[cfg(target_os = "windows")]
#[no_mangle]
pub static _fltused: i32 = 0;

#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    // A trap must never unwind across a foreign stack.
    #[cfg(target_arch = "wasm32")]
    core::arch::wasm32::unreachable();
    #[cfg(not(target_arch = "wasm32"))]
    loop {
        core::hint::spin_loop()
    }
}

#[inline(always)]
fn pair(a: usize, b: usize) -> usize {
    let h = a.max(b);
    h * (h + 1) / 2 + a.min(b)
}

// Adjacent AO columns often refer to the same four z factors. Two columns
// fit even on SSE2 where eight FP64 partial sums need four registers.
#[inline(always)]
unsafe fn same_z4(p: *const i32) -> bool {
    (0..4).all(|r| *p.add(r) == *p.add(r + 4))
}

#[inline(always)]
unsafe fn unique_z4(p: *const i32) -> bool {
    (0..4).all(|r| (0..r).all(|s| *p.add(r) != *p.add(s)))
}

#[inline(always)]
fn reduce8(s: [f64; 8], tail: f64) -> f64 {
    let a = (s[0] + s[1]) + (s[2] + s[3]);
    let b = (s[4] + s[5]) + (s[6] + s[7]);
    (a + b) + tail
}

// One scratch column per worker. Prefixes use *all* previous columns,
// including those assigned to another worker. Each result has just one writer.
// SAFETY: index[n,rank] in 0..m, l[n,rank,w], packed[m*(m+1)/2,w],
// work[m,w], out[n,n]. Only rows first..end may be mutated.
#[no_mangle]
pub unsafe extern "C" fn aether_rust_axial_v1(
    n: usize,
    m: usize,
    rank: usize,
    w: usize,
    first: usize,
    end: usize,
    index: *const i32,
    l: *const f64,
    packed: *const f64,
    work: *mut f64,
    out: *mut f64,
) -> i32 {
    if rank == 0 || first >= end || end > n || m == 0 || w == 0 {
        return -1;
    }
    let mut prefix = 0;
    for i in 0..end {
        let id = |r: usize| *index.add(rank * i + r) as usize;
        for r in 0..rank {
            if id(r) >= m {
                return -2;
            }
            prefix = prefix.max(1 + id(r));
        }
        if i < first {
            continue;
        }
        let u = l.add(rank * i * w);
        for a in 0..prefix {
            let p = |r: usize| packed.add(pair(a, id(r)) * w);
            let row = work.add(a * w);
            if rank != 4 {
                for r in 0..rank {
                    let z = p(r);
                    let weight = u.add(r * w);
                    for t in 0..w {
                        let value = *z.add(t) * *weight.add(t);
                        *row.add(t) = if r == 0 { value } else { *row.add(t) + value };
                    }
                }
                continue;
            }
            let (p0, p1, p2, p3) = (p(0), p(1), p(2), p(3));
            for t in 0..w {
                *row.add(t) = *p0.add(t) * *u.add(t)
                    + *p1.add(t) * *u.add(w + t)
                    + *p2.add(t) * *u.add(2 * w + t)
                    + *p3.add(t) * *u.add(3 * w + t);
            }
        }
        let mut j = 0;
        while j <= i {
            if rank == 4 && j < i && same_z4(index.add(4 * j)) {
                let mut a = [0.; 8];
                let mut b = [0.; 8];
                let (mut t0, mut t1) = (0., 0.);
                let width = w & !7;
                for r in 4 * j..4 * j + 4 {
                    let t = work.add(*index.add(r) as usize * w);
                    let q = l.add(r * w);
                    let q1 = q.add(4 * w);
                    for y in (0..width).step_by(8) {
                        for h in 0..8 {
                            let v = *t.add(y + h);
                            a[h] += v * *q.add(y + h);
                            b[h] += v * *q1.add(y + h);
                        }
                    }
                    for y in width..w {
                        let v = *t.add(y);
                        t0 += v * *q.add(y);
                        t1 += v * *q1.add(y);
                    }
                }
                *out.add(i * n + j) += reduce8(a, t0);
                *out.add(i * n + j + 1) += reduce8(b, t1);
                j += 2;
                continue;
            }
            let mut s = [0.0; 8];
            let mut tail = 0.;
            for r in rank * j..rank * j + rank {
                let t = work.add(*index.add(r) as usize * w);
                let q = l.add(r * w);
                let bound = w & !7;
                for y in (0..bound).step_by(8) {
                    for h in 0..8 {
                        s[h] += *t.add(y + h) * *q.add(y + h);
                    }
                }
                for y in bound..w {
                    tail += *t.add(y) * *q.add(y);
                }
            }
            *out.add(i * n + j) += reduce8(s, tail);
            j += 1;
        }
    }
    0
}

// SCF: data contains 7 blocks of n² doubles (H, P, Q, Vxc, A, B, P+Q),
// followed by immutable dense or eightfold-packed two-electron integrals.
// Flags: 1 unrestricted, 2 local exchange potential, 4 packed integrals.
#[no_mangle]
pub unsafe extern "C" fn aether_fock_v1(n: usize, flags: u32, data: *mut f64) {
    match flags {
        0 => fock::<false, false, false>(n, data),
        1 => fock::<true, false, false>(n, data),
        2 => fock::<false, true, false>(n, data),
        4 => fock::<false, false, true>(n, data),
        5 => fock::<true, false, true>(n, data),
        _ => (),
    }
}

unsafe fn fock<const SPIN: bool, const DFT: bool, const PACK: bool>(n: usize, x: *mut f64) {
    let nn = n * n;
    let (p, q, v, a, b, d, eri) = (
        x.add(nn),
        x.add(2 * nn),
        x.add(3 * nn),
        x.add(4 * nn),
        x.add(5 * nn),
        x.add(6 * nn),
        x.add(7 * nn),
    );
    if SPIN {
        for k in 0..nn {
            *d.add(k) = *p.add(k) + *q.add(k);
        }
    }
    if PACK {
        packed_rows::<SPIN>(n, x, p, q, v, a, b, d, eri);
        return;
    }
    for i in 0..n {
        let mut j = 0;
        // Independent reductions expose instruction-level parallelism without
        // ever splitting the k,l sum contributing to an individual output.
        while j + 3 <= i {
            let ij = i * n + j;
            let mut c = [0.; 4];
            let mut ka = [0.; 4];
            let mut kb = [0.; 4];
            for k in 0..n {
                let direct = eri.add(ij * nn + k * n);
                let exchange = eri.add((i * n + k) * nn + j * n);
                for l in 0..n {
                    let kl = k * n + l;
                    let density = *(if SPIN { d } else { p }).add(kl);
                    for lane in 0..4 {
                        c[lane] += *direct.add(lane * nn + l) * density;
                        if !DFT {
                            let z = *exchange.add(lane * n + l);
                            ka[lane] += z * *p.add(kl);
                            if SPIN {
                                kb[lane] += z * *q.add(kl);
                            }
                        }
                    }
                }
            }
            for lane in 0..4 {
                let row = ij + lane;
                let h = *x.add(row) + c[lane];
                let col = (j + lane) * n + i;
                *a.add(row) = h + if DFT {
                    *v.add(row)
                } else if SPIN {
                    -ka[lane]
                } else {
                    -ka[lane] / 2.
                };
                *a.add(col) = *a.add(row);
                if SPIN {
                    *b.add(row) = h - kb[lane];
                    *b.add(col) = *b.add(row);
                }
            }
            j += 4;
        }
        while j <= i {
            let ij = i * n + j;
            let (mut c, mut ka, mut kb) = (0., 0., 0.);
            for k in 0..n {
                for l in 0..n {
                    let kl = k * n + l;
                    let direct = ij * nn + kl;
                    c += *eri.add(direct) * *(if SPIN { d } else { p }).add(kl);
                    if !DFT {
                        let ex = (i * n + k) * nn + j * n + l;
                        let z = *eri.add(ex);
                        ka += z * *p.add(kl);
                        if SPIN {
                            kb += z * *q.add(kl);
                        }
                    }
                }
            }
            let h = *x.add(ij) + c;
            *a.add(ij) = h + if DFT {
                *v.add(ij)
            } else if SPIN {
                -ka
            } else {
                -ka / 2.
            };
            *a.add(j * n + i) = *a.add(ij);
            if SPIN {
                *b.add(ij) = h - kb;
                *b.add(j * n + i) = *b.add(ij);
            }
            j += 1;
        }
    }
}

// Expand only one (ik|..) row into the otherwise unused Vxc workspace.
// Consume it in both J and K before replacing it. The upper triangle of A
// holds pending Coulomb sums for this i while the lower accumulates exchange.
unsafe fn packed_rows<const SPIN: bool>(
    n: usize,
    x: *const f64,
    p: *const f64,
    q: *const f64,
    v: *mut f64,
    a: *mut f64,
    b: *mut f64,
    d: *const f64,
    eri: *const f64,
) {
    let density = if SPIN { d } else { p };
    for i in 0..n {
        let mut diag = 0.;
        for k in 0..n {
            let ik = pair(i, k);
            let row = eri.add(ik * (ik + 1) / 2);
            for j in 0..n {
                let base = j * (j + 1) / 2;
                // Only j <= i contributes to K. For higher k we don't
                // need the remaining entries of J either.
                let stop = if k <= i { j + 1 } else { (i + 1).min(j + 1) };
                let split = stop.min((ik + 1).saturating_sub(base));
                for l in 0..split {
                    let z = *row.add(base + l);
                    *v.add(j * n + l) = z;
                    *v.add(l * n + j) = z;
                }
                for l in split..stop {
                    let jl = base + l;
                    let z = *eri.add(jl * (jl + 1) / 2 + ik);
                    *v.add(j * n + l) = z;
                    *v.add(l * n + j) = z;
                }
            }
            if k <= i {
                let mut sum = 0.;
                for t in 0..n * n {
                    sum += *v.add(t) * *density.add(t);
                }
                if k == i {
                    diag = sum;
                } else {
                    *a.add(k * n + i) = sum;
                }
            }
            let mut j = 0;
            while j < i {
                let ij = i * n + j;
                let mut ka = if k != 0 { *a.add(ij) } else { 0. };
                let mut ka1 = if k != 0 { *a.add(ij + 1) } else { 0. };
                let mut kb = if k != 0 && SPIN { *b.add(ij) } else { 0. };
                let mut kb1 = if k != 0 && SPIN { *b.add(ij + 1) } else { 0. };
                for l in 0..n {
                    let z = *v.add(j * n + l);
                    let z1 = *v.add((j + 1) * n + l);
                    ka += z * *p.add(k * n + l);
                    ka1 += z1 * *p.add(k * n + l);
                    if SPIN {
                        kb += z * *q.add(k * n + l);
                        kb1 += z1 * *q.add(k * n + l);
                    }
                }
                *a.add(ij) = ka;
                *a.add(ij + 1) = ka1;
                if SPIN {
                    *b.add(ij) = kb;
                    *b.add(ij + 1) = kb1;
                }
                j += 2;
            }
            if j == i {
                let ij = i * n + j;
                let mut ka = if k != 0 { *a.add(ij) } else { 0. };
                let mut kb = if k != 0 && SPIN { *b.add(ij) } else { 0. };
                for l in 0..n {
                    let z = *v.add(j * n + l);
                    ka += z * *p.add(k * n + l);
                    if SPIN {
                        kb += z * *q.add(k * n + l);
                    }
                }
                *a.add(ij) = ka;
                if SPIN {
                    *b.add(ij) = kb;
                }
            }
        }
        for j in 0..=i {
            let (ij, ji) = (i * n + j, j * n + i);
            let h = *x.add(ij) + if j == i { diag } else { *a.add(ji) };
            *a.add(ij) = h - if SPIN { *a.add(ij) } else { *a.add(ij) / 2. };
            *a.add(ji) = *a.add(ij);
            if SPIN {
                *b.add(ij) = h - *b.add(ij);
                *b.add(ji) = *b.add(ij);
            }
        }
    }
}

// Adjoint of the full potential. A worker owns one complete y tile and
// accumulates primitives in ascending AO order. packed is zeroed by the host.
// Pass zero explicitly so this no_std kernel needs no C runtime memset.
// SAFETY: as for aether_rust_axial_v1, with dm[n,n] and no shared output.
#[no_mangle]
pub unsafe extern "C" fn aether_rust_density_v1(
    n: usize,
    m: usize,
    rank: usize,
    w: usize,
    index: *const i32,
    l: *const f64,
    dm: *const f64,
    work: *mut f64,
    packed: *mut f64,
    zero: f64,
) -> i32 {
    let mut prefix = 0;
    for i in 0..n {
        for r in rank * i..rank * i + rank {
            let k = *index.add(r) as usize;
            if k >= m {
                return -1;
            }
            prefix = prefix.max(k + 1);
        }
        for y in 0..prefix * w {
            *work.add(y) = zero;
        }
        let mut j = 0;
        while j <= i {
            let d = *dm.add(i * n + j) * if i == j { 1. } else { 2. };
            // Only fuse columns when all four factors select distinct slots.
            // Repeated slots would reorder additions within the same entry.
            let first = index.add(rank * j);
            if rank == 4
                && j + 3 <= i
                && same_z4(first)
                && same_z4(first.add(4))
                && same_z4(first.add(8))
                && unique_z4(first)
            {
                let d1 = *dm.add(i * n + j + 1) * 2.;
                let d2 = *dm.add(i * n + j + 2) * 2.;
                let d3 = *dm.add(i * n + j + 3) * if j + 3 == i { 1. } else { 2. };
                for r in 4 * j..4 * j + 4 {
                    let t = work.add(*index.add(r) as usize * w);
                    let u = l.add(r * w);
                    for y in 0..w {
                        *t.add(y) = *t.add(y)
                            + d * *u.add(y)
                            + d1 * *u.add(4 * w + y)
                            + d2 * *u.add(8 * w + y)
                            + d3 * *u.add(12 * w + y);
                    }
                }
                j += 4;
                continue;
            }
            for r in rank * j..rank * j + rank {
                let t = work.add(*index.add(r) as usize * w);
                let u = l.add(r * w);
                for y in 0..w {
                    *t.add(y) += d * *u.add(y);
                }
            }
            j += 1;
        }
        for r in rank * i..rank * i + rank {
            let b = *index.add(r) as usize;
            let u = l.add(r * w);
            for a in 0..prefix {
                let k = packed.add(pair(a, b) * w);
                let t = work.add(a * w);
                for y in 0..w {
                    *k.add(y) += *t.add(y) * *u.add(y);
                }
            }
        }
    }
    0
}

// Half of the symmetric exchange coefficient in a pair-of-pairs layout.
// Write each ab|ij once, in storage order. For interior rows a exceeds b,i,j,
// so both pair-of-pair comparisons are known. Only the faces need max/min.
// ABI buffers contain nPair*(nPair+1)/2 doubles, never overlapping.
#[cfg(not(target_arch = "wasm32"))]
#[no_mangle]
pub unsafe extern "C" fn aether_exchange_s8_v1(
    eri: *const f64, out: *mut f64, n: usize, count: usize,
) -> i32 {
    if n == 0 || n > 65535 || eri.is_null() || out.is_null() { return -1; }
    let p = n * (n + 1) / 2;
    if p * (p + 1) / 2 != count || count > isize::MAX as usize / 8 { return -1; }
    let mut off = 0;
    for a in 0..n {
        let base = a * (a + 1) / 2;
        for b in 0..=a {
            for i in 0..=a {
                let end = if i < a { i + 1 } else { b + 1 };
                let ai = base + i;
                let bi = pair(b, i);
                if b < a && i < a {
                    let ri = ai * (ai + 1) / 2;
                    let mut rj = base * (base + 1) / 2 + bi;
                    for j in 0..end {
                        let x = *eri.add(ri + pair(b, j));
                        let y = *eri.add(rj);
                        *out.add(off) = (x + y) * 0.25;
                        off += 1;
                        rj += base + j + 1;
                    }
                } else {
                    for j in 0..end {
                        let x = *eri.add(pair(ai, pair(b, j)));
                        let y = *eri.add(pair(base + j, bi));
                        *out.add(off) = (x + y) * 0.25;
                        off += 1;
                    }
                }
            }
        }
    }
    0
}

// Unpolarized Dirac exchange and VWN5 correlation (1st derivative).
// NumPy supplies vector cbrt, sqrt, log and atan. Fuse the algebra around
// them, keeping each block small and the transcendental buffers in place.
// x = sqrt(r_s), X(x) = x² + b*x + c. No fitted tables or interpolation.
// C ABI: four rows of count doubles in scratch. Other buffers: count each.
#[cfg(not(target_arch = "wasm32"))]
#[no_mangle]
pub unsafe extern "C" fn aether_vwn_args_v1(
    xbuf: *const f64, scratch: *mut f64, count: usize,
) {
    const B: f64 = 3.72744;
    const C: f64 = 12.9352;
    const X0: f64 = -0.10498;
    const Q: f64 = 6.15199081975908; // sqrt(4c-b²)
    for i in 0..count {
        let x = *xbuf.add(i);
        let den = x*x+B*x+C;
        let t = x-X0;
        *scratch.add(i) = x*x/den;
        *scratch.add(count+i) = t*t/den;
        *scratch.add(2*count+i) = Q/(2.0*x+B);
        // -x/6 * d epsilon_c/dx
        *scratch.add(3*count+i) = (-0.0310907/3.0)*(C-B*X0*x/t)/den;
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[no_mangle]
pub unsafe extern "C" fn aether_vwn_sum_v1(
    rho: *const f64, cbrt: *const f64, scratch: *const f64,
    exc: *mut f64, vxc: *mut f64, count: usize,
) {
    const ALPHA: f64 = -0.031167608678943783; // b*x0/X(x0)
    const BETA: f64 = 1.2474243062431214; // 2*(b-alpha*(2*x0+b))/Q
    for i in 0..count {
        let r = *rho.add(i);
        let ex = if r > 2.0e-15 { -0.7385587663820223 * *cbrt.add(i) } else { 0.0 };
        let ec = 0.0310907*(*scratch.add(i) - ALPHA * *scratch.add(count+i)
                            + BETA * *scratch.add(2*count+i));
        *exc.add(i) = if r >= 1.0e-15 { ex + ec } else { 0.0 };
        *vxc.add(i) = if r >= 1.0e-15 { (4.0/3.0)*ex + ec + *scratch.add(3*count+i) } else { 0.0 };
    }
}
