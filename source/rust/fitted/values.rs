// AO values on points: exp and radial derivatives once per shell, polynomials from sparse derivative lists.
const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
const TRIPLES: [(usize, usize, usize); 10] = [(0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 1, 2), (0, 2, 2), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)];
/// Derivatives of the solid harmonics: for every multi-index of order <= 3 (component order of PySCF) the triples
/// (m, monomial, coefficient).
fn derivative_lists(harm: &[(usize, usize, f64)], l: usize) -> Vec<Vec<(usize, usize, f64)>> {
    let t = tables();
    let first = if l == 0 { 0 } else { tet(l - 1) };
    let mut kinds: Vec<[usize; 3]> = vec![[0; 3]];
    for x in 0..3 { let mut d = [0; 3]; d[x] = 1; kinds.push(d); }
    for (x, y) in PAIRS { let mut d = [0; 3]; d[x] += 1; d[y] += 1; kinds.push(d); }
    for (x, y, z) in TRIPLES { let mut d = [0; 3]; d[x] += 1; d[y] += 1; d[z] += 1; kinds.push(d); }
    kinds.iter().map(|d| harm.iter().filter_map(|&(a, m, w)| {
        let (mut e, mut w) = (t.code[first + a], w);
        for x in 0..3 { for _ in 0..d[x] { w *= e[x] as f64; e[x] = e[x].saturating_sub(1); } }
        if w != 0.0 { Some((m, at(e[0], e[1], e[2]), w)) } else { None }
    }).collect()).collect()
}
/// Squared radius beyond which a shell and its derivatives stay below 1e-13.
fn reach(l: usize, e: &[f64], c: &[f64]) -> f64 {
    let f = |r2: f64| -> f64 { e.iter().zip(c).map(|(&a, &w)| w.abs() * (1.0 + 8.0 * a * a * a * r2 * r2.sqrt()) * (1.0 + r2).powf(0.5 * l as f64) * (-a * r2).exp()).sum() };
    let mut r = 1.0; while f(r) > 1e-13 && r < 1e5 { r *= 1.1; } r
}
/// Marks shells whose largest radial value on the points exceeds cut. Returns the number of functions.
#[no_mangle] pub unsafe extern "C" fn fitted_select(c: *const Ctx, n: usize, xyz: *const f64, cut: f64, keep: *mut u8) -> usize {
    let c = &*c; let p = std::slice::from_raw_parts(xyz, 3 * n);
    let mut near = vec![f64::MAX; c.natm];
    for (a, x) in c.xyz.iter().enumerate() { for k in 0..n { let r = (p[k] - x[0]).powi(2) + (p[n + k] - x[1]).powi(2) + (p[2 * n + k] - x[2]).powi(2); if r < near[a] { near[a] = r; } } }
    let mut count = 0;
    for (i, s) in c.shells.iter().enumerate() {
        // largest r^l exp(-a r^2) beyond the closest point
        let r2 = near[s.center];
        let v: f64 = s.e.iter().zip(&s.c).map(|(&a, &w)| { let r = r2.max(s.l as f64 / (2.0 * a)); w.abs() * r.powf(0.5 * s.l as f64) * (-a * r).exp() }).sum();
        let k = v > cut; *keep.add(i) = k as u8; if k { count += 2 * s.l + 1; }
    }
    count
}
/// out[component][function][point] for the kept shells. deriv 0..3 in PySCF's component order.
#[no_mangle] pub unsafe extern "C" fn fitted_values(c: *const Ctx, n: usize, xyz: *const f64, deriv: usize, keep: *const u8, count: usize, out: *mut f64) {
    let c = &*c;
    let list: Vec<u32> = (0..c.shells.len()).filter(|&i| *keep.add(i) != 0).map(|i| i as u32).collect();
    fill(c, n, [xyz, xyz.add(n), xyz.add(2 * n)], deriv, &list, count, n, out);
}
/// Values of the listed shells on n points, rows of length wide.
unsafe fn fill(c: &Ctx, n: usize, xyz: [*const f64; 3], deriv: usize, list: &[u32], count: usize, wide_row: usize, out: *mut f64) {
    let t = tables();
    let mut row = 0;
    let mut buf = vec![V::zero(); 20 * 13];
    for &i in list {
        let s = &c.shells[i as usize];
        let (l, nm, x0) = (s.l, 2 * s.l + 1, c.xyz[s.center]);
        let lists = &c.lists[l];
        let nk = [1, 4, 10, 20][deriv];
        let mut k = 0;
        while k < n {
            let wide = k + N <= n;
            let get = |x: usize| if wide { V::load(xyz[x].add(k)) } else { let mut a = [0.0; N]; for q in 0..n - k { a[q] = *xyz[x].add(k + q); } V::new(a) };
            let r = [get(0) - V::splat(x0[0]), get(1) - V::splat(x0[1]), get(2) - V::splat(x0[2])];
            let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            let mut near = false;
            for v in r2.arr() { near |= v < s.reach; }
            if !near { // nothing here to 1e-13
                for q in 0..nk * nm { let p = out.add((q / nm * count + row + q % nm) * wide_row + k); for z in 0..N.min(n - k) { *p.add(z) = 0.0; } }
                k += N; continue;
            }
            let mut g = [V::zero(); 4];
            for (&a, &w) in s.e.iter().zip(&s.c) {
                let mut e = vexp(r2.scale(-a)).scale(w);
                g[0] += e;
                for q in 1..=deriv { e = e.scale(-2.0 * a); g[q] += e; }
            }
            // monomials of degree <= l
            let mut mono = [V::splat(1.0); 84];
            for q in 1..tet(l) { let (a, p, _, _) = t.rec[q]; mono[q] = r[a as usize] * mono[p as usize]; }
            for v in buf[..nk * nm].iter_mut() { *v = V::zero(); }
            for (q, o) in lists[..nk].iter().enumerate() { for &(m, p, w) in o { buf[q * nm + m] += mono[p].scale(w); } }
            for m in 0..nm {
                let s0 = buf[m];
                let put = |comp: usize, v: V| { let p = out.add((comp * count + row + m) * wide_row + k); if wide { v.store(p) } else { let a = v.arr(); for q in 0..n - k { *p.add(q) = a[q]; } } };
                put(0, s0 * g[0]);
                if deriv == 0 { continue; }
                let d = |x: usize| buf[(1 + x) * nm + m];
                for x in 0..3 { put(1 + x, d(x) * g[0] + s0 * r[x] * g[1]); }
                if deriv == 1 { continue; }
                let p2 = |x: usize, y: usize| { let (x, y) = (x.min(y), x.max(y)); PAIRS.iter().position(|q| *q == (x, y)).unwrap_unchecked() };
                let dd = |x: usize, y: usize| buf[(4 + p2(x, y)) * nm + m];
                for (q, &(x, y)) in PAIRS.iter().enumerate() {
                    let mut a = d(x) * r[y] + d(y) * r[x];
                    if x == y { a += s0; }
                    put(4 + q, buf[(4 + q) * nm + m] * g[0] + a * g[1] + s0 * r[x] * r[y] * g[2]);
                }
                if deriv == 2 { continue; }
                for (q, &(x, y, z)) in TRIPLES.iter().enumerate() {
                    let mut a = dd(x, y) * r[z] + dd(x, z) * r[y] + dd(y, z) * r[x];
                    let mut b = d(x) * r[y] * r[z] + d(y) * r[x] * r[z] + d(z) * r[x] * r[y];
                    if x == y { a += d(z); b += s0 * r[z]; }
                    if x == z { a += d(y); b += s0 * r[y]; }
                    if y == z { a += d(x); b += s0 * r[x]; }
                    put(10 + q, buf[(10 + q) * nm + m] * g[0] + a * g[1] + b * g[2] + s0 * r[x] * r[y] * r[z] * g[3]);
                }
            }
            k += N;
        }
        row += nm;
    }
}
