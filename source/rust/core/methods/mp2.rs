// Closed-shell MP2 and SCS-MP2 with all electrons correlated: energy, relaxed density and two-particle density.
pub struct Mp2 { pub os: f64, pub ss: f64, pub p: Vec<f64>, pub w: Vec<f64>, pub ns: Vec<f64> }
pub fn mp2(x: &Ctx, f: &Fields, r: &Reference, cos: f64, css: f64) -> Option<Mp2> {
    let (n, o, c, e) = (x.nao, r.occ[0], &r.scf.c[0][..], &r.scf.e[0][..]);
    let v = n - o;
    let ov = o * v;
    let np = x.np;
    let (co, cv) = (&c[..o * n], &c[o * n..]);
    let raw = f.map(Map::Coulomb);
    let half = x.half(&raw, co, cv);
    drop(raw); f.forget(Map::Coulomb);
    let k = x.full(&half, co, cv); // (ia|jb)
    let at = |i: usize, a: usize, j: usize, b: usize| (i * v + a) * ov + j * v + b;
    let (mut t, mut tb) = (vec![0.0; ov * ov], vec![0.0; ov * ov]);
    let (mut eos, mut ess) = (0.0, 0.0);
    for i in 0..o { for a in 0..v { for j in 0..o { for b in 0..v {
        let q = at(i, a, j, b);
        t[q] = k[q] / (e[i] + e[j] - e[o + a] - e[o + b]);
        eos += t[q] * k[q]; ess += t[q] * (k[q] - k[at(i, b, j, a)]);
    } } } }
    for i in 0..o { for a in 0..v { for j in 0..o { for b in 0..v { let q = at(i, a, j, b); tb[q] = (cos + css) * t[q] - css * t[at(i, b, j, a)]; } } } }
    // unrelaxed density in the molecular orbitals
    let mut pm = vec![0.0; n * n];
    for i in 0..o { for j in 0..=i { let mut s = 0.0;
        for a in 0..v { let (q, y) = ((i * v + a) * ov, (j * v + a) * ov); s += ip(&tb[q..q + ov], &t[y..y + ov]) + ip(&t[q..q + ov], &tb[y..y + ov]); }
        pm[i * n + j] = -s; pm[j * n + i] = -s; } }
    for a in 0..v { for b in 0..=a { let mut s = 0.0;
        for i in 0..o { let (q, y) = ((i * v + a) * ov, (i * v + b) * ov); s += ip(&tb[q..q + ov], &t[y..y + ov]) + ip(&t[q..q + ov], &tb[y..y + ov]); }
        pm[(o + a) * n + o + b] = s; pm[(o + b) * n + o + a] = s; } }
    // y[p][q] = 4 d(sum Tbar K) / dU(p,q), and the half-transformed two-particle density
    let mut nmu = vec![0.0; n * n];
    let mut back = vec![0.0; np * ov];
    for jb in 0..ov {
        let m = x.unpack(&half.z[jb * np..(jb + 1) * np], 1.0);
        let tj: Vec<f64> = (0..ov).map(|ia| tb[ia * ov + jb]).collect(); // [i][a]
        let ta = mul(&tj, cv, o, v, n, false); // [i][nu]
        let ti = mul(&tj, co, v, o, n, true);  // [a][nu]
        let (q, y) = (mul(&ta, &m, o, n, n, false), mul(&ti, &m, v, n, n, false));
        for i in 0..o { for u in 0..n { nmu[i * n + u] += q[i * n + u]; } }
        for a in 0..v { for u in 0..n { nmu[(o + a) * n + u] += y[a * n + u]; } }
        let d = mul(co, &ta, n, o, n, true); // C_i(mu) Tbar(i,a) C_a(nu)
        let mut p = 0;
        for u in 0..n { for w in 0..=u { back[p * ov + jb] = d[u * n + w] + d[w * n + u]; p += 1; } }
    }
    drop(half);
    let mut ym = vec![0.0; n * n];
    for q in 0..n { for p in 0..n { ym[p * n + q] = 4.0 * unsafe { dot(nmu.as_ptr().add(q * n), c.as_ptr().add(p * n), n) }; } }
    // 2 Gamma(mu nu, la si), symmetrised, in the packed order of the integrals
    let mut ns = vec![0.0; tri(np)];
    for p in 0..np {
        let h = mul(&back[p * ov..(p + 1) * ov], cv, o, v, n, false);
        let d = mul(co, &h, n, o, n, true);
        let mut q = 0;
        for u in 0..n { for w in 0..=u { if q > p { break; } ns[tri(p) + q] = d[u * n + w] + d[w * n + u]; q += 1; } }
    }
    drop(back);
    let g = |d: &[f64]| f.apply(Map::Fock(1.0), d);
    let (p, w) = relax(n, o, c, e, pm, &ym, 1.0, &g)?;
    Some(Mp2 { os: eos, ss: ess, p, w, ns })
}
impl Mp2 {
    // 1/2 D D + D P = 1/2 (D + P)(D + P) - 1/2 P P, then the non-separable part
    pub fn gradient(&self, c: &Ctx, d: &[f64], tol: f64, g: &mut [f64]) {
        let mut s = d.to_vec();
        add_to(1.0, &self.p, &mut s);
        c.grad1(&s, &s, &self.w, g);
        c.grad2(&[(&s, 1.0), (&self.p, -1.0)], &[(&s, 0.25), (&self.p, -0.25)], Some(&self.ns), tol, g);
    }
}
