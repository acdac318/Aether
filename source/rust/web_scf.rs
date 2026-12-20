//! FP64 molecular kernels for the offline and browser workers. Only the Wasm
//! build links this module. The binding supplies disjoint checked workspaces.
extern "C" {
    fn sqrt(x: f64) -> f64;
}

// Iterate over contiguous rows, retaining the original k reduction order.
#[inline(always)]
unsafe fn multiply(a: *const f64, b: *const f64, c: *mut f64, n: usize, t: bool) {
    for i in 0..n {
        let row = c.add(i * n);
        for j in 0..n {
            *row.add(j) = 0.0;
        }
        for k in 0..n {
            let x = *a.add(if t { k * n + i } else { i * n + k });
            let r = b.add(k * n);
            for j in 0..n {
                *row.add(j) += x * *r.add(j);
            }
        }
    }
}

// X, S, F, P, two scratch matrices. Compute X^T (FPS - SPF) X in one pass
// across the interface, overwriting P with the residual.
#[no_mangle]
pub unsafe extern "C" fn aether_commutator_v1(n: usize, x: *mut f64) {
    let nn = n * n;
    let s = x.add(nn);
    let f = s.add(nn);
    let p = f.add(nn);
    let ps = p.add(nn);
    let fps = ps.add(nn);
    multiply(p, s, ps, n, false);
    multiply(f, ps, fps, n, false);
    for i in 0..n {
        for j in 0..n {
            *ps.add(i * n + j) = *fps.add(i * n + j) - *fps.add(j * n + i);
        }
    }
    multiply(ps, x, fps, n, false);
    multiply(x, fps, p, n, true);
}

// X, S, F, P, A, V, C, n eigenvalues and n permutation indices.
// Cyclic Jacobi. Store the eigenvectors as rows during rotations. The
// off-diagonal test, pivot order, original asymmetric roundoff in X^T F X,
// stable eigenvalue ordering and occupation are preserved.
#[no_mangle]
pub unsafe extern "C" fn aether_orbitals_v1(
    n: usize,
    occ: usize,
    weight: f64,
    sine: f64,
    cosine: f64,
    x: *mut f64,
) -> u32 {
    if n == 0 || occ > n {
        return 0;
    }
    let nn = n * n;
    let f = x.add(2 * nn);
    let p = f.add(nn);
    let a = p.add(nn);
    let v = a.add(nn);
    let c = v.add(nn);
    let val = c.add(nn);
    let perm = val.add(n) as *mut usize;
    multiply(f, x, p, n, false);
    multiply(x, p, a, n, true);
    for i in 0..nn {
        *v.add(i) = 0.0;
    }
    for i in 0..n {
        *v.add(i * n + i) = 1.0;
    }
    for _ in 0..64 {
        let mut done = true;
        for i in 0..n {
            let ii = a.add(i * n + i);
            for j in i + 1..n {
                let off = *a.add(i * n + j);
                if off.abs() < 2e-14 {
                    continue;
                }
                done = false;
                let jj = a.add(j * n + j);
                let tau = (*jj - *ii) / (2.0 * off);
                let t = (if tau < 0.0 { -1.0 } else { 1.0 }) / (tau.abs() + sqrt(1.0 + tau * tau));
                let cs = 1.0 / sqrt(1.0 + t * t);
                let sn = t * cs;
                *ii -= t * off;
                *jj += t * off;
                *a.add(i * n + j) = 0.0;
                *a.add(j * n + i) = 0.0;
                let vi = v.add(i * n);
                let vj = v.add(j * n);
                for k in 0..n {
                    let u = *vi.add(k);
                    let w = *vj.add(k);
                    *vi.add(k) = cs * u - sn * w;
                    *vj.add(k) = sn * u + cs * w;
                }
                for k in 0..n {
                    if k == i || k == j {
                        continue;
                    }
                    let u = *a.add(k * n + i);
                    let w = *a.add(k * n + j);
                    let l = cs * u - sn * w;
                    let r = sn * u + cs * w;
                    *a.add(k * n + i) = l;
                    *a.add(k * n + j) = r;
                    *a.add(i * n + k) = l;
                    *a.add(j * n + k) = r;
                }
            }
        }
        if done {
            for k in 0..n {
                let e = *a.add(k * n + k);
                let mut b = k;
                while b > 0 && *val.add(b - 1) > e {
                    *val.add(b) = *val.add(b - 1);
                    *perm.add(b) = *perm.add(b - 1);
                    b -= 1;
                }
                *val.add(b) = e;
                *perm.add(b) = k;
            }
            for k in 0..n {
                let src = v.add(*perm.add(k) * n);
                for i in 0..n {
                    *a.add(i * n + k) = *src.add(i);
                }
            }
            multiply(x, a, c, n, false);
            if sine != 0.0 && occ > 0 && occ < n {
                for i in 0..n {
                    let h = c.add(i * n + occ - 1);
                    let l = h.add(1);
                    let u = *h;
                    *h = cosine * u + sine * *l;
                    *l = cosine * *l - sine * u;
                }
            }
            for i in 0..n {
                for j in 0..=i {
                    let mut d = 0.0;
                    for k in 0..occ {
                        d += *c.add(i * n + k) * *c.add(j * n + k);
                    }
                    *p.add(i * n + j) = weight * d;
                    *p.add(j * n + i) = weight * d;
                }
            }
            return 1;
        }
    }
    0
}

// Boys table and derivatives use exactly the same FP64 operation tree and
// grid as chem.js. Each pair of primitive terms shares one radial expansion.
#[inline(always)]
unsafe fn radial(table: *const f64, rho: f64, d2: f64, order: usize) -> [f64; 5] {
    let t = rho * d2;
    let mut r = [0.0; 5];
    if t >= 48.0 {
        r[0] = 0.5 * sqrt(core::f64::consts::PI / t);
        for m in 1..=order {
            r[m] = -((2 * m - 1) as f64) * r[m - 1] / d2;
        }
    } else {
        let f = t * 32.0;
        let floor = f as usize;
        let grid = floor + ((f - floor as f64) >= 0.5) as usize;
        let d = grid as f64 / 32.0 - t;
        let (d2, d3, d4, d5, d6) = (d / 2.0, d / 3.0, d / 4.0, d / 5.0, d / 6.0);
        let mut scale = 1.0;
        for m in 0..=order {
            let a = table.add(grid * 16 + m);
            r[m] = scale
                * (*a
                    + d * (*a.add(1)
                        + d2 * (*a.add(2)
                            + d3 * (*a.add(3)
                                + d4 * (*a.add(4) + d5 * (*a.add(5) + d6 * *a.add(6)))))));
            scale *= -2.0 * rho;
        }
    }
    r
}

#[inline(always)]
fn hermite(code: usize, x: f64, y: f64, z: f64, r: &[f64; 5]) -> f64 {
    match code {
        0 => r[0],
        1 => x * r[1],
        5 => y * r[1],
        25 => z * r[1],
        2 => x * x * r[2] + r[1],
        10 => y * y * r[2] + r[1],
        50 => z * z * r[2] + r[1],
        6 => x * y * r[2],
        26 => x * z * r[2],
        30 => y * z * r[2],
        3 => x * (x * x * r[3] + 3.0 * r[2]),
        15 => y * (y * y * r[3] + 3.0 * r[2]),
        75 => z * (z * z * r[3] + 3.0 * r[2]),
        7 => y * (x * x * r[3] + r[2]),
        27 => z * (x * x * r[3] + r[2]),
        11 => x * (y * y * r[3] + r[2]),
        35 => z * (y * y * r[3] + r[2]),
        51 => x * (z * z * r[3] + r[2]),
        55 => y * (z * z * r[3] + r[2]),
        31 => x * y * z * r[3],
        4 => x * x * (x * x * r[4] + 6.0 * r[3]) + 3.0 * r[2],
        20 => y * y * (y * y * r[4] + 6.0 * r[3]) + 3.0 * r[2],
        100 => z * z * (z * z * r[4] + 6.0 * r[3]) + 3.0 * r[2],
        8 => x * y * (x * x * r[4] + 3.0 * r[3]),
        28 => x * z * (x * x * r[4] + 3.0 * r[3]),
        16 => y * x * (y * y * r[4] + 3.0 * r[3]),
        40 => y * z * (y * y * r[4] + 3.0 * r[3]),
        76 => z * x * (z * z * r[4] + 3.0 * r[3]),
        80 => z * y * (z * z * r[4] + 3.0 * r[3]),
        12 => x * x * y * y * r[4] + (x * x + y * y) * r[3] + r[2],
        52 => x * x * z * z * r[4] + (x * x + z * z) * r[3] + r[2],
        60 => y * y * z * z * r[4] + (y * y + z * z) * r[3] + r[2],
        32 => y * z * (x * x * r[4] + r[3]),
        36 => x * z * (y * y * r[4] + r[3]),
        56 => x * y * (z * z * r[4] + r[3]),
        _ => core::arch::wasm32::unreachable(),
    }
}

// Terms: length, p, x, y, z then sparse derivative columns. Columns:
// derivative code, row count, followed by (local row, weighted value) pairs.
// In the s-only scalar branch multiply the common factor once at the end,
// matching the scalar JS repulsion() path exactly.
#[no_mangle]
pub unsafe extern "C" fn aether_eri_block_v1(
    table: *const f64,
    out: *mut f64,
    mut a: *const f64,
    b: *const f64,
    na: usize,
    nb: usize,
    rows: usize,
    width: usize,
    order: usize,
    pref: f64,
) {
    let scalar = rows == 1 && width == 1 && order == 0;
    for i in 0..rows * width {
        *out.add(i) = 0.0;
    }
    for _ in 0..na {
        let end = a.add(*a as usize);
        let mut q = b;
        for _ in 0..nb {
            let qend = q.add(*q as usize);
            let x = *a.add(2) - *q.add(2);
            let y = *a.add(3) - *q.add(3);
            let z = *a.add(4) - *q.add(4);
            let den = *a.add(1) + *q.add(1);
            let r = radial(
                table,
                *a.add(1) * *q.add(1) / den,
                x * x + y * y + z * z,
                order,
            );
            if scalar {
                *out += *a.add(8) * *q.add(8) / sqrt(den) * r[0];
            } else {
                let k = pref / sqrt(den);
                let mut t = a.add(5);
                while t < end {
                    let mut u = q.add(5);
                    let code = *t as usize;
                    let ni = *t.add(1) as usize;
                    while u < qend {
                        let sign = *u as usize;
                        let nj = *u.add(1) as usize;
                        let h = hermite(code + sign, x, y, z, &r);
                        if h != 0.0 {
                            let scale = if sign & 1 == 0 { k * h } else { -k * h };
                            for i in 0..ni {
                                let row = out.add((*t.add(2 + 2 * i) as usize) * width);
                                let coeff = scale * *t.add(3 + 2 * i);
                                for j in 0..nj {
                                    *row.add(*u.add(2 + 2 * j) as usize) +=
                                        coeff * *u.add(3 + 2 * j);
                                }
                            }
                        }
                        u = u.add(2 + 2 * nj);
                    }
                    t = t.add(2 + 2 * ni);
                }
            }
            q = qend;
        }
        a = end;
    }
    if scalar {
        *out = pref * *out;
    }
}

// Persistent LDA-X grid. The binding writes each AO and weight exactly once.
// Reduce by rows as in the JS worker. cbrt comes from the same Math.cbrt
// implementation in both paths, retaining the original rounding.
// A unique link name prevents LLVM from replacing the import with a
// compiler-builtins implementation with slightly different rounding.
#[link(wasm_import_module = "env")]
extern "C" {
    #[link_name = "aether_math_cbrt"]
    fn cbrt(x: f64) -> f64;
}
#[no_mangle]
pub unsafe extern "C" fn aether_exchange_grid_v1(
    n: usize,
    points: usize,
    size: usize,
    factor: f64,
    p: *mut f64,
) {
    let v = p.add(n * n);
    let energy = v.add(n * n);
    let w = energy.add(2);
    let ao = w.add(size);
    for i in 0..n * n {
        *v.add(i) = 0.0;
    }
    let mut ex = 0.0;
    let mut ne = 0.0;
    for g in 0..points {
        let x = ao.add(g * n);
        let mut rho = 0.0;
        for i in 0..n {
            let a = p.add(i * n);
            let mut row = 0.0;
            for j in 0..i {
                row += *a.add(j) * *x.add(j);
            }
            rho += *x.add(i) * (2.0 * row + *a.add(i) * *x.add(i));
        }
        if rho < 1e-20 {
            continue;
        }
        let s = factor * cbrt(rho) * *w.add(g);
        ex += 0.75 * s * rho;
        ne += *w.add(g) * rho;
        for i in 0..n {
            let t = s * *x.add(i);
            let row = v.add(i * n);
            for j in 0..=i {
                *row.add(j) += t * *x.add(j);
            }
        }
    }
    *energy = ex;
    *energy.add(1) = ne;
}
