// One self-consistent solver for any set of particle blocks: closed shells, spin pairs, electrons with quantum nuclei.
pub struct Block { pub n: usize, pub at: usize, pub s: Vec<f64>, pub h: Vec<f64>, pub occ: usize, pub w: f64 }
pub enum Guess { Density(Vec<Vec<f64>>), Orbitals(Vec<Vec<f64>>) }
pub struct Scf { pub energy: f64, pub cycles: usize, pub checks: usize, pub error: f64, pub d: Vec<Vec<f64>>, pub c: Vec<Vec<f64>>, pub e: Vec<Vec<f64>> }
// Potential of every block without its one-body part, and the interaction energy, for given densities (and occupied rows).
pub type Field<'a> = dyn Fn(&[Vec<f64>], Option<&[Vec<f64>]>) -> (Vec<Vec<f64>>, f64) + 'a;
// With an exact field, iterate on the cheap one plus a fixed difference exact - cheap, refresh that difference at the
// current density, and accept only a residual measured with the exact field.
pub fn scf(b: &[Block], cheap: &Field, exact: Option<&Field>, guess: Guess, constant: f64, conv: f64, etol: f64, maxit: usize) -> Option<Scf> {
    let nb = b.len();
    let mut x = Vec::new();
    for q in b {
        let (w, u) = eigh(&q.s, q.n)?;
        if w[0] < 1e-8 { return None; }
        // symmetric orthogonaliser keeps the DIIS error comparable between geometries
        let mut o = vec![0.0; q.n * q.n];
        for k in 0..q.n { let r = &u[k * q.n..(k + 1) * q.n]; let f = w[k].sqrt().recip(); for i in 0..q.n { add_to(f * r[i], r, &mut o[i * q.n..(i + 1) * q.n]); } }
        x.push(o);
    }
    let mut orb: Option<Vec<Vec<f64>>> = None; // occupied rows behind d
    let mut d: Vec<Vec<f64>> = match guess {
        Guess::Density(d) => d,
        Guess::Orbitals(c) => { let q: Vec<Vec<f64>> = c.iter().zip(b).map(|(c, b)| orthonormal(c, &b.s, b.n, b.occ)).collect(); let d = q.iter().zip(b).map(|(q, b)| density(q, b.n, b.occ, b.w)).collect(); orb = Some(q); d }
    };
    let diag = |k: usize, f: &[f64]| -> Option<(Vec<f64>, Vec<f64>)> { let n = b[k].n; let t = mul(&x[k], &mul(f, &x[k], n, n, n, false), n, n, n, false); let (e, v) = eigh(&t, n)?; Some((e, mul(&v, &x[k], n, n, n, false))) };
    // A superposition of atomic densities can commute with F by symmetry without being idempotent.
    let first = if orb.is_some() { 1 } else { 2 };
    let two = exact.is_some();
    let (mut fine, mut checks, mut delta, mut shift, mut target) = (false, 0usize, Vec::<Vec<f64>>::new(), 0.0, 3e-2);
    let mut hist: Vec<(Vec<Vec<f64>>, Vec<f64>)> = Vec::new();
    let mut last: Option<f64> = None;
    for it in 1..=maxit {
        let (mut f, mut e) = cheap(&d, orb.as_deref());
        if fine {
            let (g, y) = exact.unwrap()(&d, orb.as_deref());
            checks += 1;
            delta = g.iter().zip(&f).map(|(g, f)| g.iter().zip(f).map(|(a, b)| a - b).collect()).collect();
            shift = y - e;
            hist.clear(); last = None;
        }
        e += shift + constant;
        let mut r = Vec::new();
        for k in 0..nb {
            let n = b[k].n;
            for i in 0..n * n { e += d[k][i] * b[k].h[i]; f[k][i] += b[k].h[i] + if delta.is_empty() { 0.0 } else { delta[k][i] }; }
            let fds = mul(&f[k], &mul(&d[k], &b[k].s, n, n, n, false), n, n, n, false);
            let mut c = vec![0.0; n * n];
            for i in 0..n { for j in 0..n { c[i * n + j] = (fds[i * n + j] - fds[j * n + i]) / b[k].w; } }
            r.extend(mul(&x[k], &mul(&c, &x[k], n, n, n, false), n, n, n, false));
        }
        let err = r.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let de = last.map(|l| (e - l).abs());
        last = Some(e);
        if !e.is_finite() { return None; }
        let mut done = false;
        if two {
            if fine { fine = false; target = (err * 3e-3).max(conv * 0.3); done = err < conv; }
            else if err < target { fine = true; if it < maxit { continue; } }
        } else { done = err < conv && (de.map_or(false, |x| x < etol) || err < conv * 1e-2); }
        if done && it >= first {
            let (mut c, mut ev) = (Vec::new(), Vec::new());
            for k in 0..nb { let (a, v) = diag(k, &f[k])?; ev.push(a); c.push(v); }
            return Some(Scf { energy: e, cycles: it, checks, error: err, d, c, e: ev });
        }
        hist.push((f.clone(), r));
        if hist.len() > 8 { hist.remove(0); }
        while hist.len() > 1 { // Pulay extrapolation with one set of coefficients for all blocks
            let m = hist.len();
            let w = m + 2;
            let mut a = vec![0.0; (m + 1) * w];
            let mut top = 0.0f64;
            for i in 0..m { for j in 0..=i { let v = ip(&hist[i].1, &hist[j].1); a[i * w + j] = v; a[j * w + i] = v; if i == j { top = top.max(v); } } }
            for i in 0..m { for j in 0..m { a[i * w + j] /= top; } a[i * w + m] = 1.0; a[m * w + i] = 1.0; }
            a[m * w + m + 1] = 1.0;
            match solve(&mut a, m + 1) {
                Some(z) if z[..m].iter().all(|v| v.abs() < 20.0) => { for k in 0..nb { f[k].iter_mut().for_each(|v| *v = 0.0); for (i, h) in hist.iter().enumerate() { add_to(z[i], &h.0[k], &mut f[k]); } } break; }
                _ => { hist.remove(0); }
            }
        }
        let mut rows = Vec::new();
        for k in 0..nb { let (_, c) = diag(k, &f[k])?; d[k] = density(&c, b[k].n, b[k].occ, b[k].w); rows.push(c[..b[k].occ * b[k].n].to_vec()); }
        orb = Some(rows);
    }
    None
}

// Closed-shell orbital response, common to every post-SCF gradient. p: unrelaxed correction in the orbital basis
// (occupied-occupied and virtual-virtual blocks). y[p][q] = d(two-particle energy)/dU(p,q) with C_q' = C_q + sum_p C_p U(p,q).
// g(D) = J(D) - K(D)/2. Returns the relaxed correction and the energy-weighted matrix including the reference, in AOs.
pub fn relax(n: usize, o: usize, c: &[f64], e: &[f64], mut p: Vec<f64>, y: &[f64], reference: f64, g: &dyn Fn(&[f64]) -> Vec<f64>) -> Option<(Vec<f64>, Vec<f64>)> {
    let v = n - o;
    let ao = |x: &[f64]| mul(c, &mul(x, c, n, n, n, false), n, n, n, true);
    let mo = |x: &[f64]| { let t = mul(c, x, n, n, n, false); let mut r = vec![0.0; n * n]; for i in 0..n { for j in 0..n { r[i * n + j] = ip(&t[i * n..(i + 1) * n], &c[j * n..(j + 1) * n]); } } r };
    let gp = mo(&g(&ao(&p)));
    // (e_a - e_i) z + G(2 (z + z^T)) = -(Theta_ai - Theta_ia)
    let rhs: Vec<f64> = (0..o * v).map(|k| { let (a, i) = (o + k / o, k % o); -(y[a * n + i] + 4.0 * gp[a * n + i] - y[i * n + a]) }).collect();
    let gap: Vec<f64> = (0..o * v).map(|k| e[o + k / o] - e[k % o]).collect();
    let z = conjugate(&rhs, &gap, 1e-10, |z| {
        let mut x = vec![0.0; n * n];
        for k in 0..o * v { let (a, i) = (o + k / o, k % o); x[a * n + i] = 2.0 * z[k]; x[i * n + a] = 2.0 * z[k]; }
        let r = mo(&g(&ao(&x)));
        (0..o * v).map(|k| gap[k] * z[k] + r[(o + k / o) * n + k % o]).collect()
    })?;
    for k in 0..o * v { let (a, i) = (o + k / o, k % o); p[a * n + i] = 0.5 * z[k]; p[i * n + a] = 0.5 * z[k]; }
    let relaxed = ao(&p);
    let gr = mo(&g(&relaxed));
    let mut w = vec![0.0; n * n];
    for i in 0..n { for j in 0..n { if (i < o) == (j < o) { w[i * n + j] = 0.25 * (y[i * n + j] + y[j * n + i]) + 0.5 * p[i * n + j] * (e[i] + e[j]) + if i < o { 2.0 * gr[i * n + j] } else { 0.0 }; } } }
    for i in 0..o { w[i * n + i] += 2.0 * reference * e[i]; }
    for k in 0..o * v { let (a, i) = (o + k / o, k % o); let t = 0.5 * (y[i * n + a] + z[k] * e[i]); w[a * n + i] = t; w[i * n + a] = t; }
    Some((relaxed, ao(&w)))
}
