// Becke cells: s(nu) = (1 - p(p(p(nu)))) / 2 with nu = mu + a (1 - mu^2), and s(-nu) = 1 - s(nu).
#[inline(always)] fn step(nu: V) -> (V, V) { // s and ds/dnu
    let p = |x: V| x.scale(1.5) - (x * x * x).scale(0.5);
    let one = V::splat(1.0);
    let (a, b) = (p(nu), p(p(nu)));
    ((one - p(b)).scale(0.5), ((one - b * b) * (one - a * a) * (one - nu * nu)).scale(-0.5 * 3.375))
}
/// Cell weight of atom `home` on n points (energy null), or the derivative with respect to all nuclei of
/// sum_k energy[k] ln w[k], the points moving with their atom. far[b * natm + c] = 1/R, shift the size adjustment.
#[no_mangle] pub unsafe extern "C" fn fitted_cells(natm: usize, xyz: *const f64, far: *const f64, shift: *const f64, home: usize, n: usize, r: *const f64, energy: *const f64, out: *mut f64) {
    let mut p = vec![V::zero(); natm];
    let mut l = vec![V::zero(); natm];
    let mut u = vec![[V::zero(); 3]; natm];
    let mut f = vec![[V::zero(); 3]; natm];
    let mut k = 0;
    while k < n {
        let wide = k + N <= n;
        let get = |x: *const f64| if wide { V::load(x.add(k)) } else { let mut a = [0.0; N]; for q in 0..N { a[q] = *x.add((k + q).min(n - 1)); } V::new(a) };
        let q = [get(r), get(r.add(n)), get(r.add(2 * n))];
        for b in 0..natm {
            for x in 0..3 { u[b][x] = q[x] - V::splat(*xyz.add(3 * b + x)); }
            l[b] = (u[b][0] * u[b][0] + u[b][1] * u[b][1] + u[b][2] * u[b][2]).sqrt();
            p[b] = V::splat(1.0);
        }
        let one = V::splat(1.0);
        for b in 1..natm { for c in 0..b {
            let mu = (l[b] - l[c]).scale(*far.add(b * natm + c));
            let (s, _) = step(mu + (one - mu * mu).scale(*shift.add(b * natm + c)));
            p[b] = p[b] * s; p[c] = p[c] * (one - s);
        } }
        let mut total = V::zero();
        for b in 0..natm { total += p[b]; }
        if energy.is_null() {
            let w = (p[home] / total).arr();
            for q in 0..N.min(n - k) { *out.add(k + q) = w[q]; }
        } else {
            let mut e = get(energy);
            if !wide { let mut a = e.arr(); for q in n - k..N { a[q] = 0.0; } e = V::new(a); }
            let inv = one / total;
            for b in 0..natm { p[b] = V::zero() - p[b] * inv * e; l[b] = one / l[b].max(1e-12); }
            p[home] += e;
            for b in 1..natm { for c in 0..b {
                let (y, a) = (*far.add(b * natm + c), *shift.add(b * natm + c));
                let mu = (one / l[b] - one / l[c]).scale(y);
                let (s, d) = step(mu + (one - mu * mu).scale(a));
                let t = d * (one - mu.scale(2.0 * a)) * (p[b] / s.max(1e-14) - p[c] / (one - s).max(1e-14));
                let (tb, tc, m) = (t * l[b], t * l[c], t * mu.scale(y));
                for x in 0..3 {
                    let dx = m.scale(*xyz.add(3 * b + x) - *xyz.add(3 * c + x)).scale(y);
                    let (vb, vc) = ((u[b][x] * tb).scale(y), (u[c][x] * tc).scale(y));
                    f[b][x] = f[b][x] - vb - dx; f[c][x] += vc + dx; f[home][x] += vb - vc;
                }
            } }
        }
        k += N;
    }
    if !energy.is_null() { for b in 0..natm { for x in 0..3 { *out.add(3 * b + x) = f[b][x].sum(); } } }
}
