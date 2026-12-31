// Dense linear algebra, packed symmetric maps and small iterative solvers shared by every method.
pub fn mul(a: &[f64], b: &[f64], n: usize, m: usize, k: usize, ta: bool) -> Vec<f64> {
    // c[n,k] = op(a)[n,m] b[m,k]
    let mut c = vec![0.0; n * k];
    for i in 0..n { let row = &mut c[i * k..(i + 1) * k]; for l in 0..m {
        let x = if ta { a[l * n + i] } else { a[i * m + l] };
        if x == 0.0 { continue; }
        let r = &b[l * k..(l + 1) * k];
        unsafe { axpy(x, r.as_ptr(), row.as_mut_ptr(), k); }
    } }
    c
}
#[inline(always)] unsafe fn axpy(x: f64, r: *const f64, o: *mut f64, n: usize) {
    let v = V::splat(x);
    let m = n / N * N;
    let mut j = 0;
    while j < m { (V::load(o.add(j)) + v * V::load(r.add(j))).store(o.add(j)); j += N; }
    while j < n { *o.add(j) += x * *r.add(j); j += 1; }
}
#[inline(always)] unsafe fn dot(a: *const f64, b: *const f64, n: usize) -> f64 {
    let m = n / (2 * N) * (2 * N);
    let (mut s, mut t) = (V::zero(), V::zero());
    let mut j = 0;
    while j < m { s += V::load(a.add(j)) * V::load(b.add(j)); t += V::load(a.add(j + N)) * V::load(b.add(j + N)); j += 2 * N; }
    let mut r = (s + t).sum();
    while j < n { r += *a.add(j) * *b.add(j); j += 1; }
    r
}
// Householder tridiagonalisation and implicit QL (EISPACK tred2/tql2). Rows of the result are eigenvectors.
pub fn eigh(a: &[f64], n: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    let mut z = a.to_vec();
    let (mut d, mut e) = (vec![0.0; n], vec![0.0; n]);
    for i in (1..n).rev() {
        let mut h = 0.0;
        if i > 1 {
            let mut scale = 0.0;
            for k in 0..i { scale += z[i * n + k].abs(); }
            if scale == 0.0 { e[i] = z[i * n + i - 1]; } else {
                for k in 0..i { z[i * n + k] /= scale; h += z[i * n + k] * z[i * n + k]; }
                let f = z[i * n + i - 1];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g; h -= f * g; z[i * n + i - 1] = f - g;
                let mut ff = 0.0;
                // e = A u / h with the symmetric lower triangle
                for j in 0..i { e[j] = 0.0; }
                let (lo, hi) = z.split_at_mut(i * n);
                let u = &hi[..i];
                for j in 0..i { unsafe {
                    let row = lo.as_ptr().add(j * n);
                    e[j] += dot(row, u.as_ptr(), j + 1);
                    axpy(u[j], row, e.as_mut_ptr(), j);
                } }
                for j in 0..i { e[j] /= h; ff += e[j] * u[j]; }
                let hh = ff / (h + h);
                for j in 0..i { e[j] -= hh * u[j]; }
                for j in 0..i { unsafe {
                    axpy(-u[j], e.as_ptr(), lo.as_mut_ptr().add(j * n), j + 1);
                    axpy(-e[j], u.as_ptr(), lo.as_mut_ptr().add(j * n), j + 1);
                } }
            }
        } else { e[i] = z[i * n + i - 1]; }
        d[i] = h;
    }
    e[0] = 0.0;
    // accumulate the transformations: v[row] are the transposed vectors
    let mut v = vec![0.0; n * n];
    for i in 0..n { v[i * n + i] = 1.0; }
    let diag: Vec<f64> = (0..n).map(|i| z[i * n + i]).collect();
    let mut w = vec![0.0; n];
    for i in 1..n { if d[i] != 0.0 {
        let h = d[i];
        // Q <- Q (1 - u u^T / h), stored transposed: rows k < i
        for x in w[..i].iter_mut() { *x = 0.0; }
        unsafe {
            for k in 0..i { axpy(z[i * n + k], v.as_ptr().add(k * n), w.as_mut_ptr(), i); }
            for k in 0..i { axpy(-z[i * n + k] / h, w.as_ptr(), v.as_mut_ptr().add(k * n), i); }
        }
    } }
    d.copy_from_slice(&diag);
    for i in 1..n { e[i - 1] = e[i]; }
    e[n - 1] = 0.0;
    // v holds Q with A = Q T Q^T; rotate columns of Q. Work on the transpose for unit stride.
    let mut q = vec![0.0; n * n];
    for i in 0..n { for j in 0..n { q[j * n + i] = v[i * n + j]; } }
    for l in 0..n {
        let mut it = 0;
        loop {
            let mut m = l;
            while m + 1 < n { let dd = d[m].abs() + d[m + 1].abs(); if e[m].abs() <= f64::EPSILON * dd { break; } m += 1; }
            if m == l { break; }
            it += 1;
            if it > 60 { return None; }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = (g * g + 1.0).sqrt();
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut i = m;
            let mut early = false;
            while i > l {
                i -= 1;
                let mut f = s * e[i];
                let b = c * e[i];
                r = (f * f + g * g).sqrt();
                e[i + 1] = r;
                if r == 0.0 { d[i + 1] -= p; e[m] = 0.0; early = true; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                unsafe {
                    let (x, y) = (q.as_mut_ptr().add(i * n), q.as_mut_ptr().add((i + 1) * n));
                    let (vs, vc) = (V::splat(s), V::splat(c));
                    let k1 = n / N * N;
                    let mut k = 0;
                    while k < k1 {
                        let (u, w) = (V::load(x.add(k)), V::load(y.add(k)));
                        (vs * u + vc * w).store(y.add(k));
                        (vc * u - vs * w).store(x.add(k));
                        k += N;
                    }
                    while k < n { f = *y.add(k); *y.add(k) = s * *x.add(k) + c * f; *x.add(k) = c * *x.add(k) - s * f; k += 1; }
                }
            }
            if early { continue; }
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&i, &j| d[i].partial_cmp(&d[j]).unwrap());
    let mut u = vec![0.0; n * n];
    for k in 0..n { u[k * n..(k + 1) * n].copy_from_slice(&q[o[k] * n..(o[k] + 1) * n]); }
    Some((o.iter().map(|&i| d[i]).collect(), u))
}

// In place: (ij|kl) -> (ij|kl) - 1/4[(ik|jl)+(il|jk)] over the three pairings of every sorted quadruple.
pub fn to_rhf(v: &mut [f64], n: usize, cx: f64, th: usize) { let f = 0.25 * cx; if f != 0.0 { pairings(v, n, th, |x, y, z| (x - f * (y + z), y - f * (x + z), z - f * (x + y))) } }
pub fn to_exchange(v: &mut [f64], n: usize, th: usize) { pairings(v, n, th, |x, y, z| (0.25 * (y + z), 0.25 * (x + z), 0.25 * (x + y))) }
#[inline(always)]
fn pairings(v: &mut [f64], n: usize, threads: usize, f: impl Fn(f64, f64, f64) -> (f64, f64, f64) + Sync) {
    let p = Shared(v.as_mut_ptr());
    // all three pairings share the largest AO a, so different a never touch the same element
    share(threads, n, || (), |_, m| { let p = &p; let a = n - 1 - m; let ta = tri(a); for b in 0..=a { let tb = tri(b); for k in 0..=b {
        let u0 = tri(ta + b) + tri(k);
        let v0 = tri(ta + k) + tb;
        for l in 0..=k { unsafe {
            let u = p.0.add(u0 + l);
            let w = p.0.add(v0 + l);
            let t = if a == b { w } else { p.0.add(tri(ta + l) + tb + k) };
            let (x, y, z) = f(*u, *w, *t);
            *u = x; *w = y; *t = z;
        } }
    } } });
}
// y = M x for a packed symmetric matrix, one pass over memory
pub fn spmv(m: &[f64], x: &[f64], y: &mut [f64], threads: usize) {
    spmv_prefix(m, x, y, threads, &[]);
}
// In a coupled map the end of each nuclear row is identically zero.
// Keep complete SIMD groups so the reduction order stays the same.
fn spmv_prefix(m: &[f64], x: &[f64], y: &mut [f64], threads: usize, ends: &[usize]) {
    let n = x.len();
    if threads == 1 || n <= 1500 {
        y.fill(0.0);
        rows(m, x, y, 0, n, ends);
        return;
    }
    let blocks = if threads > 1 && n > 1500 { 8 * threads } else { 1 };
    let edge = |k: usize| ((k as f64 / blocks as f64).sqrt() * n as f64) as usize / 2 * 2; // equal areas
    let parts = share(if blocks > 1 { threads } else { 1 }, blocks, || vec![0.0; n], |y: &mut Vec<f64>, k| { let k = blocks - 1 - k; rows(m, x, y, edge(k), if k + 1 == blocks { n } else { edge(k + 1) }, ends) });
    for v in y.iter_mut() { *v = 0.0; }
    for p in &parts { for k in 0..n { y[k] += p[k]; } }
}
fn rows(m: &[f64], x: &[f64], y: &mut [f64], first: usize, last: usize, ends: &[usize]) {
    unsafe {
        let (xp, yp) = (x.as_ptr(), y.as_mut_ptr());
        for i in first..last {
            let r = m.as_ptr().add(tri(i));
            let xi = V::splat(x[i]);
            let (mut s, mut t) = (V::zero(), V::zero());
            let stop = ends.get(i).map_or(i, |&end| i.min(end));
            let b = stop / (2 * N) * (2 * N);
            let mut j = 0;
            while j < b {
                let (u, w) = (V::load(r.add(j)), V::load(r.add(j + N)));
                s += u * V::load(xp.add(j)); t += w * V::load(xp.add(j + N));
                (V::load(yp.add(j)) + xi * u).store(yp.add(j));
                (V::load(yp.add(j + N)) + xi * w).store(yp.add(j + N));
                j += 2 * N;
            }
            let mut d = (s + t).sum();
            while j < stop { let u = *r.add(j); d += u * x[j]; *yp.add(j) += x[i] * u; j += 1; }
            *yp.add(i) += d + *r.add(i) * x[i];
        }
    }
}
pub fn density(c: &[f64], n: usize, occ: usize, w: f64) -> Vec<f64> {
    let mut d = vec![0.0; n * n];
    for k in 0..occ { let r = &c[k * n..(k + 1) * n]; for i in 0..n { unsafe { axpy(w * r[i], r.as_ptr(), d.as_mut_ptr().add(i * n), n); } } }
    d
}
fn orthonormal(c: &[f64], s: &[f64], n: usize, occ: usize) -> Vec<f64> {
    let mut o = c[..occ * n].to_vec();
    for _ in 0..2 { for i in 0..occ {
        let si = mul(&o[i * n..(i + 1) * n], s, 1, n, n, false);
        let nn = unsafe { dot(si.as_ptr(), o.as_ptr().add(i * n), n) }.sqrt().recip();
        for k in 0..n { o[i * n + k] *= nn; }
        for j in i + 1..occ { unsafe { let x = dot(si.as_ptr(), o.as_ptr().add(j * n), n) * nn; let r = o.as_ptr().add(i * n); axpy(-x, r, o.as_mut_ptr().add(j * n), n); } }
    } }
    o
}
fn solve(a: &mut [f64], n: usize) -> Option<Vec<f64>> {
    let c = n + 1;
    for k in 0..n {
        let mut p = k;
        for i in k + 1..n { if a[i * c + k].abs() > a[p * c + k].abs() { p = i; } }
        if a[p * c + k].abs() < 1e-14 { return None; }
        for j in 0..c { a.swap(k * c + j, p * c + j); }
        for i in k + 1..n { let f = a[i * c + k] / a[k * c + k]; for j in k..c { a[i * c + j] -= f * a[k * c + j]; } }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() { let mut s = a[i * c + n]; for j in i + 1..n { s -= a[i * c + j] * x[j]; } x[i] = s / a[i * c + i]; }
    Some(x)
}

#[inline] fn ip(a: &[f64], b: &[f64]) -> f64 { unsafe { dot(a.as_ptr(), b.as_ptr(), a.len()) } }
#[inline] fn add_to(x: f64, a: &[f64], b: &mut [f64]) { unsafe { axpy(x, a.as_ptr(), b.as_mut_ptr(), a.len()) } }
pub fn transpose(a: &[f64], n: usize) -> Vec<f64> { let mut t = vec![0.0; n * n]; for i in 0..n { for j in 0..n { t[j * n + i] = a[i * n + j]; } } t }
// A x = b for a symmetric positive definite action with a diagonal preconditioner
pub fn conjugate(b: &[f64], diag: &[f64], tol: f64, act: impl Fn(&[f64]) -> Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let (mut x, mut r) = (vec![0.0; n], b.to_vec());
    let mut s: Vec<f64> = r.iter().zip(diag).map(|(a, d)| a / d).collect();
    let mut d = s.clone();
    let mut rs = ip(&r, &s);
    for _ in 0..100 {
        if r.iter().fold(0.0f64, |m, v| m.max(v.abs())) < tol { return Some(x); }
        let a = act(&d);
        let t = rs / ip(&d, &a);
        add_to(t, &d, &mut x); add_to(-t, &a, &mut r);
        for k in 0..n { s[k] = r[k] / diag[k]; }
        let new = ip(&r, &s);
        for k in 0..n { d[k] = s[k] + new / rs * d[k]; }
        rs = new;
    }
    None
}
// Lowest eigenpairs of a symmetric action (Davidson). act maps a list of vectors to a list of images.
pub fn davidson(diag: &[f64], want: usize, tol: f64, act: impl Fn(&[Vec<f64>]) -> Vec<Vec<f64>>) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let n = diag.len();
    let want = want.min(n);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| diag[*a].partial_cmp(&diag[*b]).unwrap());
    let mut fresh: Vec<Vec<f64>> = order[..(want + want.min(4)).min(n)].iter().map(|&k| { let mut v = vec![0.0; n]; v[k] = 1.0; v }).collect();
    // a small deterministic component in every direction reaches symmetry sectors absent from the unit vectors
    for (s, v) in fresh.iter_mut().enumerate() { for k in 0..n { v[k] += 1e-3 * (((k + 1) * (2 * s + 3)) as f64 * 0.7548776662).sin(); } }
    let (mut b, mut a): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
    for _ in 0..80 {
        let mut add: Vec<Vec<f64>> = Vec::new();
        for mut v in fresh.drain(..) {
            for _ in 0..2 { for q in b.iter().chain(&add) { let t = ip(&v, q); add_to(-t, q, &mut v); } }
            let s = ip(&v, &v).sqrt();
            if s > 1e-9 { for x in v.iter_mut() { *x /= s; } add.push(v); }
        }
        if add.is_empty() { return None; }
        a.extend(act(&add)); b.extend(add);
        let m = b.len();
        let mut h = vec![0.0; m * m];
        for i in 0..m { for j in 0..=i { let t = 0.5 * (ip(&b[i], &a[j]) + ip(&b[j], &a[i])); h[i * m + j] = t; h[j * m + i] = t; } }
        let (w, u) = eigh(&h, m)?;
        let take = |src: &[Vec<f64>], k: usize| { let mut v = vec![0.0; n]; for i in 0..m { add_to(u[k * m + i], &src[i], &mut v); } v };
        let mut worst = 0.0f64;
        for k in 0..want.min(m) {
            let (x, y) = (take(&b, k), take(&a, k));
            let r: Vec<f64> = (0..n).map(|i| y[i] - w[k] * x[i]).collect();
            let e = ip(&r, &r).sqrt();
            worst = worst.max(e);
            if e > tol { fresh.push((0..n).map(|i| { let d = w[k] - diag[i]; r[i] / if d.abs() < 0.05 { if d < 0.0 { -0.05 } else { 0.05 } } else { d } }).collect()); }
        }
        if worst <= tol && m >= want || m == n { return Some((w[..want].to_vec(), (0..want).map(|k| take(&b, k)).collect())); }
        if m + fresh.len() > (want * 8 + 24).min(n) { // restart from the current Ritz vectors
            let keep = (want + 4).min(m);
            let (nb, na): (Vec<_>, Vec<_>) = ((0..keep).map(|k| take(&b, k)).collect(), (0..keep).map(|k| take(&a, k)).collect());
            b = nb; a = na;
        }
    }
    None
}
