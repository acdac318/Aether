//! FP64 kernels for Aether. No allocation, fast math or change of reduction tree.
//! All pointers refer to disjoint, contiguous, caller-owned arrays.
//! The bindings verify buffer lengths before entering this ABI.
#![no_std]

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
            prefix = prefix.max(1 + id(r));
        }
        if prefix > m {
            return -2;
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
        for j in 0..=i {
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
            let a = (s[0] + s[1]) + (s[2] + s[3]);
            let b = (s[4] + s[5]) + (s[6] + s[7]);
            *out.add(i * n + j) += (a + b) + tail;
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
    for i in 0..n {
        for j in 0..=i {
            let ij = i * n + j;
            let (mut c, mut ka, mut kb) = (0., 0., 0.);
            for k in 0..n {
                for l in 0..n {
                    let kl = k * n + l;
                    let direct = if PACK {
                        pair(pair(i, j), pair(k, l))
                    } else {
                        ij * nn + kl
                    };
                    c += *eri.add(direct) * *(if SPIN { d } else { p }).add(kl);
                    if !DFT {
                        let ex = if PACK {
                            pair(pair(i, k), pair(j, l))
                        } else {
                            (i * n + k) * nn + j * n + l
                        };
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
        for j in 0..=i {
            let d = *dm.add(i * n + j) * if i == j { 1. } else { 2. };
            for r in rank * j..rank * j + rank {
                let t = work.add(*index.add(r) as usize * w);
                let u = l.add(r * w);
                for y in 0..w {
                    *t.add(y) += d * *u.add(y);
                }
            }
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
