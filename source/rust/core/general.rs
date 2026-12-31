// Quartets that contain d or f shells. Numeric, structurally sparse Hermite coefficients;
// one runtime-sized routine for every class, vectorised over Hermite or AO indices.
const LH: usize = 6;              // largest Hermite order of a pair (f f)
const HM: usize = 84;             // tet(6)
const LT: usize = 2 * LH + 1;     // plus one for gradients
const NRT: usize = 560;           // tet(13)
pub const fn tet(l: usize) -> usize { (l + 1) * (l + 2) * (l + 3) / 6 }
pub struct Tables { code: Vec<[u8; 3]>, sum: Vec<u16>, up: Vec<[u16; 3]>, rec: Vec<(u8, u16, u16, f64)>, odd: Vec<bool> }
pub fn tables() -> &'static Tables {
    static T: std::sync::OnceLock<Tables> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut code = Vec::new();
        for n in 0..=LT + 1 { for t in (0..=n).rev() { for u in (0..=n - t).rev() { code.push([t as u8, u as u8, (n - t - u) as u8]); } } }
        let at = |t: usize, u: usize, v: usize| { let n = t + u + v; let k = u + v; (if n == 0 { 0 } else { tet(n - 1) }) + k * (k + 1) / 2 + v };
        let mut sum = vec![0u16; HM * HM];
        for i in 0..HM { for j in 0..HM { let (a, b) = (code[i], code[j]); sum[i * HM + j] = at((a[0] + b[0]) as usize, (a[1] + b[1]) as usize, (a[2] + b[2]) as usize) as u16; } }
        let mut up = Vec::new();
        for c in &code[..tet(LT)] { let c = [c[0] as usize, c[1] as usize, c[2] as usize]; up.push([at(c[0] + 1, c[1], c[2]) as u16, at(c[0], c[1] + 1, c[2]) as u16, at(c[0], c[1], c[2] + 1) as u16]); }
        let mut rec = vec![(0u8, 0u16, 0u16, 0.0)];
        for c in &code[1..] {
            let ax = (0..3).filter(|&k| c[k] > 0).min_by_key(|&k| c[k]).unwrap();
            let mut d = [c[0] as usize, c[1] as usize, c[2] as usize];
            d[ax] -= 1;
            let i1 = at(d[0], d[1], d[2]);
            let k = d[ax];
            let i2 = if k > 0 { d[ax] -= 1; at(d[0], d[1], d[2]) } else { 0 };
            rec.push((ax as u8, i1 as u16, i2 as u16, k as f64));
        }
        let odd = code.iter().map(|c| (c[0] + c[1] + c[2]) & 1 == 1).collect();
        Tables { code, sum, up, rec, odd }
    })
}
// R(t,u,v) through order l. b[m] = (-2 rho)^m F_m * prefactor.
#[inline(always)]
unsafe fn hermite_all(t: &Tables, l: usize, x: &[V; 3], b: &[V], out: &mut [V; NRT + 120]) {
    out[0] = b[l];
    let mut old: [V; NRT] = uninit();
    for m in (0..l).rev() {
        let n = tet(l - m - 1);
        old[..n].copy_from_slice(&out[..n]);
        out[0] = b[m];
        for i in 1..tet(l - m) {
            let (a, p, q, c) = *t.rec.get_unchecked(i);
            let v = x[a as usize] * old[p as usize];
            out[i] = if c == 0.0 { v } else { v + old[q as usize].scale(c) };
        }
    }
}
unsafe fn boys_any(tab: *const f64, t: V, m: usize, out: &mut [V; LT + 2]) {
    macro_rules! go { ($($k:expr),*) => { match m { $($k => { let f = boys::<{ $k + 1 }>(tab, t); for i in 0..=$k { out[i] = f[i]; } })* _ => unreachable!() } } }
    go!(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13)
}

pub struct Fun { pub ao: usize, pub l: usize, pub m: usize, pub c: Vec<f64>, pub t: Vec<([u8; 3], f64)> }
// Real solid harmonics in PySCF order, unit normalised on the sphere.
pub fn harmonics(l: usize, m: usize) -> Vec<([u8; 3], f64)> {
    let p = core::f64::consts::PI;
    let s = |x: f64| x.sqrt();
    match (l, m) {
        (0, _) => vec![([0, 0, 0], s(0.25 / p))],
        (1, k) => { let mut c = [0u8; 3]; c[k] = 1; vec![(c, s(0.75 / p))] }
        (2, 0) => vec![([1, 1, 0], s(3.75 / p))],
        (2, 1) => vec![([0, 1, 1], s(3.75 / p))],
        (2, 2) => { let c = s(0.3125 / p); vec![([0, 0, 2], 2.0 * c), ([2, 0, 0], -c), ([0, 2, 0], -c)] }
        (2, 3) => vec![([1, 0, 1], s(3.75 / p))],
        (2, 4) => { let c = s(0.9375 / p); vec![([2, 0, 0], c), ([0, 2, 0], -c)] }
        (3, 0) => { let c = s(35.0 / (32.0 * p)); vec![([2, 1, 0], 3.0 * c), ([0, 3, 0], -c)] }
        (3, 1) => vec![([1, 1, 1], s(105.0 / (4.0 * p)))],
        (3, 2) => { let c = s(21.0 / (32.0 * p)); vec![([0, 1, 2], 4.0 * c), ([2, 1, 0], -c), ([0, 3, 0], -c)] }
        (3, 3) => { let c = s(7.0 / (16.0 * p)); vec![([0, 0, 3], 2.0 * c), ([2, 0, 1], -3.0 * c), ([0, 2, 1], -3.0 * c)] }
        (3, 4) => { let c = s(21.0 / (32.0 * p)); vec![([1, 0, 2], 4.0 * c), ([3, 0, 0], -c), ([1, 2, 0], -c)] }
        (3, 5) => { let c = s(105.0 / (16.0 * p)); vec![([2, 0, 1], c), ([0, 2, 1], -c)] }
        (3, 6) => { let c = s(35.0 / (32.0 * p)); vec![([3, 0, 0], c), ([1, 2, 0], -3.0 * c)] }
        _ => panic!("angular momentum"),
    }
}
// 1D Hermite coefficients e[l][l'][t]
type E1 = [[[f64; 9]; 5]; 5];
fn e1(la: usize, lb: usize, pa: f64, pb: f64, v: f64) -> E1 {
    let mut e = [[[0.0; 9]; 5]; 5];
    e[0][0][0] = 1.0;
    let step = |s: &[f64; 9], x: f64| { let mut o = [0.0; 9]; for t in 0..8 { o[t] = x * s[t] + (t + 1) as f64 * s[t + 1] + if t > 0 { v * s[t - 1] } else { 0.0 }; } o };
    for i in 0..=la { if i > 0 { e[i][0] = step(&e[i - 1][0], pa); } for j in 1..=lb { e[i][j] = step(&e[i][j - 1], pb); } }
    e
}
// Structurally sparse coefficient lists: (Hermite index, pair function), values per primitive for bra and ket use
#[derive(Default)]
pub struct Sparse { at: Vec<(u16, u16)>, bra: Vec<f64>, ket: Vec<f64> }
pub struct Gen { pub nf: usize, pub nfp: usize, pub nh: usize, pub nl: usize, pub l: usize, e: Sparse, s: [Sparse; 3], pub ao: Vec<(u32, u32)> }
fn build_gen(sa: &Shell, sb: &Shell, p: &Pair) -> Gen {
    let t = tables();
    let (la, lb) = (sa.lmax(), sb.lmax());
    let l = la + lb;
    let nf = sa.f.len() * sb.f.len();
    let nh = tet(l);
    let nl = if l > 0 { tet(l - 1) } else { 0 };
    let mut g = Gen { nf, nfp: (nf + N - 1) / N * N, nh, nl, l, e: Sparse::default(), s: Default::default(), ao: Vec::new() };
    for a in &sa.f { for b in &sb.f { g.ao.push((a.ao as u32, b.ao as u32)); } }
    let fill = |pa: &[f64], pb: &[f64], v: f64, al: f64, be: f64, w: &dyn Fn(usize, usize) -> f64, e: &mut [f64], s: &mut [Vec<f64>; 3]| {
        let ex: Vec<E1> = (0..3).map(|k| e1(la, lb, pa[k], pb[k], v)).collect();
        let dx: Vec<E1> = (0..3).map(|k| { let mut o = [[[0.0; 9]; 5]; 5]; for i in 0..=la { for j in 0..=lb { for t in 0..9 {
            o[i][j][t] = if i > 0 { -be * i as f64 * ex[k][i - 1][j][t] } else { 0.0 } + if j > 0 { al * j as f64 * ex[k][i][j - 1][t] } else { 0.0 }; } } } o }).collect();
        let mut f = 0;
        for (ia, a) in sa.f.iter().enumerate() { for (ib, b) in sb.f.iter().enumerate() {
            let c0 = w(ia, ib);
            for (ca, xa) in &a.t { for (cb, xb) in &b.t {
                let c = c0 * xa * xb;
                let q: Vec<(usize, usize)> = (0..3).map(|k| (ca[k] as usize, cb[k] as usize)).collect();
                for h in 0..nh { let z = t.code[h]; let z = [z[0] as usize, z[1] as usize, z[2] as usize];
                    if (0..3).any(|k| z[k] > q[k].0 + q[k].1) { continue; }
                    let v = [ex[0][q[0].0][q[0].1][z[0]], ex[1][q[1].0][q[1].1][z[1]], ex[2][q[2].0][q[2].1][z[2]]];
                    e[h * nf + f] += c * v[0] * v[1] * v[2];
                    if h < nl { for k in 0..3 { let mut y = v; y[k] = dx[k][q[k].0][q[k].1][z[k]]; s[k][h * nf + f] += c * y[0] * y[1] * y[2]; } }
                }
            } }
            f += 1;
        } }
    };
    // pattern at a generic (or one-centre) geometry
    let probe = if p.same { [0.0; 3] } else { [0.731, -0.417, 0.593] };
    let mut e = vec![0.0; nh * nf];
    let mut s = [vec![0.0; nl.max(1) * nf], vec![0.0; nl.max(1) * nf], vec![0.0; nl.max(1) * nf]];
    fill(&probe, &[-0.377 * probe[0], -1.21 * probe[1], -0.83 * probe[2]], 0.37, 0.41, 0.59, &|_, _| 1.0, &mut e, &mut s);
    let list = |m: &[f64]| -> Vec<(u16, u16)> { (0..m.len()).filter(|&k| m[k].abs() > 1e-12).map(|k| ((k / nf) as u16, (k % nf) as u16)).collect() };
    g.e.at = list(&e);
    for k in 0..3 { g.s[k].at = if p.same { Vec::new() } else { list(&s[k]) }; }
    for i in 0..p.n { unsafe {
        let get = |k: usize| *p.f(k).add(i);
        for x in e.iter_mut() { *x = 0.0; }
        for x in s.iter_mut() { for y in x.iter_mut() { *y = 0.0; } }
        let (ka, kb) = (get(FI) as usize / 64, get(FI) as usize % 64);
        let k0 = get(FK);
        fill(&[get(FA), get(FA + 1), get(FA + 2)], &[get(FB), get(FB + 1), get(FB + 2)], get(FV), get(FAL), get(FBE), &|a, b| k0 * sa.f[a].c[ka] * sb.f[b].c[kb], &mut e, &mut s);
        let put = |sp: &mut Sparse, m: &[f64]| for &(h, f) in &sp.at { let v = m[h as usize * nf + f as usize]; sp.bra.push(v); sp.ket.push(if t.odd[h as usize] { -v } else { v }); };
        put(&mut g.e, &e);
        for k in 0..3 { put(&mut g.s[k], &s[k]); }
    } }
    g
}
#[inline(always)] unsafe fn row(a: *mut f64, x: f64, b: *const f64, n: usize) { // a += x b over whole lanes
    let v = V::splat(x);
    let mut k = 0;
    while k < n { V::load(a.add(k)).fma(v, V::load(b.add(k))).store(a.add(k)); k += N; }
}
#[inline(always)] unsafe fn full(a: *const f64, b: *const f64, n: usize) -> f64 { let mut s = V::zero(); let mut k = 0; while k < n { s = s.fma(V::load(a.add(k)), V::load(b.add(k))); k += N; } s.sum() }
pub struct Scratch { gt: Vec<f64>, gs: Vec<f64>, h: Vec<f64>, t: Vec<f64>, u: Vec<f64>, g: Vec<f64>, d: Vec<f64> }
impl Scratch { pub fn new() -> Scratch { let z = |n: usize| vec![0.0; n]; Scratch { gt: Vec::new(), gs: Vec::new(), h: z(HM * (HM + N)), t: z(49 * (HM + N)), u: z(HM * (49 + N)), g: z(40 * 52 * (HM + 3 * 56 + 4 * N)), d: z(HM * (HM + 3 * 56 + 4 * N)) } } }
#[inline(always)] unsafe fn setup(c: &Ctx, p: &Pair, i: usize, q: &Pair, j: usize, m: usize, t: &Tables, r: &mut [V; NRT + 120]) {
    let (pp, qp) = (V::splat(*p.f(FP).add(i)), V::load(q.f(FP).add(j)));
    let inv = V::splat(1.0) / (pp + qp);
    let rho = pp * qp * inv;
    let x = [V::splat(*p.f(FX).add(i)) - V::load(q.f(FX).add(j)), V::splat(*p.f(FX + 1).add(i)) - V::load(q.f(FX + 1).add(j)), V::splat(*p.f(FX + 2).add(i)) - V::load(q.f(FX + 2).add(j))];
    let mut b: [V; LT + 2] = uninit();
    boys_any(c.tab.as_ptr(), rho * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]), m, &mut b);
    let mut s = inv.sqrt().scale(TWO_PI_52);
    let f = rho.scale(-2.0);
    b[0] = b[0] * s;
    for k in 1..=m { s = s * f; b[k] = b[k] * s; }
    hermite_all(t, m, &x, &b, r);
}
pub unsafe fn eri_gen(c: &Ctx, p: &Pair, q: &Pair, w: &mut Scratch, out: &mut [f64]) {
    let (gp, gq) = (p.g.as_ref().unwrap(), q.g.as_ref().unwrap());
    let t = tables();
    let (nb, nk, nhb, nhk) = (gp.nf, gq.nf, gp.nh, gq.nh);
    let hp = (nhb + N - 1) / N * N;
    let kp = gq.nfp;
    for x in out[..nb * kp].iter_mut() { *x = 0.0; }
    let l = gp.l + gq.l;
    let mut r: [V; NRT + 120] = uninit();
    let nz = gq.e.at.len();
    for i in 0..p.n {
        let bp = *p.f(FQ).add(i);
        if bp * *q.f(FQ) < c.prim { break; }
        for x in w.t[..nk * hp].iter_mut() { *x = 0.0; }
        let mut j = 0;
        while j < q.np && bp * *q.f(FQ).add(j) >= c.prim {
            setup(c, p, i, q, j, l, t, &mut r);
            let rp = r.as_ptr() as *const f64;
            for lane in 0..N { let k = j + lane; if k >= q.n || bp * *q.f(FQ).add(k) < c.prim { break; }
                for a in 0..nhk { let s = t.sum.as_ptr().add(a * HM); let o = w.h.as_mut_ptr().add(a * hp);
                    for b in 0..nhb { *o.add(b) = *rp.add(*s.add(b) as usize * N + lane); } }
                let e = gq.e.ket.as_ptr().add(k * nz);
                for (m, &(h, f)) in gq.e.at.iter().enumerate() { row(w.t.as_mut_ptr().add(f as usize * hp), *e.add(m), w.h.as_ptr().add(h as usize * hp), nhb); }
            }
            j += N;
        }
        for h in 0..nhb { for f in 0..nk { *w.u.get_unchecked_mut(h * kp + f) = *w.t.get_unchecked(f * hp + h); } }
        let e = gp.e.bra.as_ptr().add(i * gp.e.at.len());
        for (m, &(h, f)) in gp.e.at.iter().enumerate() { row(out.as_mut_ptr().add(f as usize * kp), *e.add(m), w.u.as_ptr().add(h as usize * kp), nk); }
    }
}
// gam[bra function][ket function, padded]; derivatives on the four centres are added to out.
pub unsafe fn grad_gen(c: &Ctx, p: &Pair, q: &Pair, w: &mut Scratch, gam: &[f64], tau: f64, out: &mut [f64; 12]) -> f64 {
    let (gp, gq) = (p.g.as_ref().unwrap(), q.g.as_ref().unwrap());
    let t = tables();
    let (nb, nhb, nhk) = (gp.nf, gp.nh, gq.nh);
    let kp = gq.nfp;
    let l = gp.l + gq.l;
    let nr = tet(l);
    // ket density in Hermite functions, followed by its three split derivatives
    let hk = (nhk + N - 1) / N * N;
    let nl = gq.nl;
    let lk = (nl + N - 1) / N * N;
    let wide = hk + if q.same { 0 } else { 3 * lk };
    let need = q.n * nb * wide;
    if w.g.len() < need { w.g.resize(need, 0.0); }
    let nbp = (nb + N - 1) / N * N;
    fit(&mut w.gt, gq.nf * nbp); fit(&mut w.gs, wide * nbp);
    for a in 0..nb { for f in 0..gq.nf { *w.gt.get_unchecked_mut(f * nbp + a) = *gam.get_unchecked(a * kp + f); } }
    let b0 = *p.f(FQ);
    for k in 0..q.n {
        if b0 * *q.f(FQ).add(k) < tau { break; }
        for x in w.gs[..wide * nbp].iter_mut() { *x = 0.0; }
        let (o, y) = (w.gs.as_mut_ptr(), w.gt.as_ptr());
        let e = gq.e.ket.as_ptr().add(k * gq.e.at.len());
        for (m, &(h, f)) in gq.e.at.iter().enumerate() { row(o.add(h as usize * nbp), *e.add(m), y.add(f as usize * nbp), nb); }
        if !q.same { for x in 0..3 { let s = &gq.s[x]; let e = s.ket.as_ptr().add(k * s.at.len());
            for (m, &(h, f)) in s.at.iter().enumerate() { row(o.add((hk + x * lk + h as usize) * nbp), *e.add(m), y.add(f as usize * nbp), nb); } } }
        let g = w.g.as_mut_ptr().add(k * nb * wide);
        for c in 0..wide { for a in 0..nb { *g.add(a * wide + c) = *o.add(c * nbp + a); } }
    }
    let mut r: [V; NRT + 120] = uninit();
    let mut energy = 0.0;
    let mut acc = [0.0; 12];
    let mut dens = [0.0f64; NRT];
    for i in 0..p.n {
        let bp = *p.f(FQ).add(i);
        if bp * *q.f(FQ) < tau { break; }
        let (al, be) = (*p.f(FAL).add(i), *p.f(FBE).add(i));
        let mub = -2.0 * al * be * *p.f(FP).add(i);
        let ep = gp.e.bra.as_ptr().add(i * gp.e.at.len());
        let mut j = 0;
        while j < q.np && bp * *q.f(FQ).add(j) >= tau {
            setup(c, p, i, q, j, l + 1, t, &mut r);
            let rp = r.as_ptr() as *const f64;
            for lane in 0..N { let k = j + lane; if k >= q.n || bp * *q.f(FQ).add(k) < tau { break; }
                let g = w.g.as_ptr().add(k * nb * wide);
                for x in w.d[..nhb * wide].iter_mut() { *x = 0.0; }
                let d = w.d.as_mut_ptr();
                for (m, &(h, f)) in gp.e.at.iter().enumerate() { row(d.add(h as usize * wide), *ep.add(m), g.add(f as usize * wide), wide); }
                for x in dens[..nr].iter_mut() { *x = 0.0; }
                let (mut u, mut v, mut en) = ([0.0; 3], [0.0; 3], 0.0);
                // R as a dense (bra Hermite, ket Hermite) block: every contraction below runs over whole lanes
                let hm = w.h.as_mut_ptr();
                for h in 0..nhb { let s = t.sum.as_ptr().add(h * HM); let o = hm.add(h * hk); let z = d.add(h * wide);
                    for a in 0..nhk { let q = *s.add(a) as usize; *o.add(a) = *rp.add(q * N + lane); *dens.get_unchecked_mut(q) += *z.add(a); } }
                for h in 0..nhb { let (o, z) = (hm.add(h * hk) as *const f64, d.add(h * wide) as *const f64);
                    en += full(z, o, hk);
                    if !q.same { for x in 0..3 { v[x] += full(z.add(hk + x * lk), o, lk); } } }
                if !p.same { for h in 0..gp.nl { for f in 0..nb { *w.t.get_unchecked_mut(h * nb + f) = full(g.add(f * wide), hm.add(h * hk), hk); } }
                    for x in 0..3 { let s = &gp.s[x]; let e = s.bra.as_ptr().add(i * s.at.len());
                        for (m, &(h, f)) in s.at.iter().enumerate() { u[x] += *e.add(m) * *w.t.get_unchecked(h as usize * nb + f as usize); } } }
                let mut f = [0.0; 3];
                for m in 0..nr { let y = *dens.get_unchecked(m); let s = t.up.get_unchecked(m); for x in 0..3 { f[x] += y * *rp.add(s[x] as usize * N + lane); } }
                energy += en;
                let (ga, de) = (*q.f(FAL).add(k), *q.f(FBE).add(k));
                let muk = -2.0 * ga * de * *q.f(FP).add(k);
                for x in 0..3 {
                    let y = u[x] + mub * p.ab[x] * en;
                    let z = v[x] + muk * q.ab[x] * en;
                    acc[x] += al * f[x] + y; acc[3 + x] += be * f[x] - y;
                    acc[6 + x] += z - ga * f[x]; acc[9 + x] -= z + de * f[x];
                }
            }
            j += N;
        }
    }
    for k in 0..12 { out[k] = acc[k]; }
    energy
}
