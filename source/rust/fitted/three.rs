// McMurchie-Davidson with one trick: a solid harmonic times exp(-q r^2) equals S(d/dQ) exp(-q r^2) / (2q)^l, so a
// fitting function needs Hermite terms of order l only.
const LP: usize = 8;                         // largest order of an orbital pair (g g)
const LT: usize = 14;                        // largest order of the Coulomb recursion
const NR: usize = tet(LT);
const STRIDE: usize = 21;                    // F_0..F_19 and exp(-T)
const TMAX: f64 = 48.0;
const TWO_PI_52: f64 = 34.986836655249725;
pub const fn tet(l: usize) -> usize { (l + 1) * (l + 2) * (l + 3) / 6 }
fn at(t: usize, u: usize, v: usize) -> usize { let n = t + u + v; let k = u + v; (if n == 0 { 0 } else { tet(n - 1) }) + k * (k + 1) / 2 + v }

pub struct Tables { code: Vec<[usize; 3]>, up: Vec<[u16; 3]>, rec: Vec<(u8, u16, u16, f64)>, sum: Vec<Vec<u16>>, boys: Vec<f64> }
pub fn tables() -> &'static Tables {
    static T: std::sync::OnceLock<Tables> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut code = Vec::new();
        for n in 0..=LT + 1 { for t in (0..=n).rev() { for u in (0..=n - t).rev() { code.push([t, u, n - t - u]); } } }
        let up = code[..tet(LT)].iter().map(|c| [at(c[0] + 1, c[1], c[2]) as u16, at(c[0], c[1] + 1, c[2]) as u16, at(c[0], c[1], c[2] + 1) as u16]).collect();
        let mut rec = vec![(0, 0, 0, 0.0)];
        for c in &code[1..] {
            let ax = (0..3).filter(|&k| c[k] > 0).min_by_key(|&k| c[k]).unwrap();
            let mut d = *c; d[ax] -= 1;
            let (one, k) = (at(d[0], d[1], d[2]), d[ax]);
            let two = if k > 0 { d[ax] -= 1; at(d[0], d[1], d[2]) } else { 0 };
            rec.push((ax as u8, one as u16, two as u16, k as f64));
        }
        // sum[l][h * ncart(l) + c]: index of Hermite code h plus the c-th code of degree l
        let sum = (0..=6).map(|l| { let first = if l == 0 { 0 } else { tet(l - 1) }; let mut s = Vec::new();
            for a in &code[..tet(LP)] { for b in &code[first..tet(l)] { s.push(at(a[0] + b[0], a[1] + b[1], a[2] + b[2]) as u16); } } s }).collect();
        let mut boys = vec![0.0; (48 * 32 + 1) * STRIDE];
        for i in 0..=48 * 32 {
            let x = i as f64 / 32.0; let e = (-x).exp(); let mut f = 0.0;
            for m in (0..=160usize).rev() { f = (2.0 * x * f + e) / (2 * m + 1) as f64; if m < STRIDE - 1 { boys[i * STRIDE + m] = f; } }
            boys[i * STRIDE + STRIDE - 1] = e;
        }
        Tables { code, up, rec, sum, boys }
    })
}
// F_0..F_m for one lane group: Taylor step at the highest order, then downward recursion
#[inline(always)]
unsafe fn boys(tab: *const f64, t: V, m: usize, f: &mut [V; LT + 1]) {
    let ts = t.arr();
    let mut inside = true;
    for l in 0..N { inside &= ts[l] < TMAX; }
    if inside {
        let (mut rows, mut ds) = ([tab; N], [0.0; N]);
        for l in 0..N { let k = (ts[l] * 32.0 + 0.5) as usize; ds[l] = k as f64 * 0.03125 - ts[l]; rows[l] = tab.add(k * STRIDE); }
        let d = V::new(ds);
        let c = |k: usize| V::gather(&rows, k);
        f[m] = c(m) + d * (c(m + 1) + d.scale(0.5) * (c(m + 2) + d.scale(1.0 / 3.0) * (c(m + 3) + d.scale(0.25) * (c(m + 4) + d.scale(0.2) * c(m + 5)))));
        if m > 0 {
            let one = V::splat(1.0);
            let e = c(STRIDE - 1) * (one + d * (one + d.scale(0.5) * (one + d.scale(1.0 / 3.0) * (one + d.scale(0.25) * (one + d.scale(0.2) * (one + d.scale(1.0 / 6.0)))))));
            let t2 = t + t;
            for k in (0..m).rev() { f[k] = (t2 * f[k + 1] + e).scale(1.0 / (2 * k + 1) as f64); }
        }
        return;
    }
    let mut a = [[0.0; N]; LT + 1];
    for l in 0..N {
        let x = ts[l];
        if x >= TMAX { a[0][l] = 0.5 * (core::f64::consts::PI / x).sqrt(); for k in 1..=m { a[k][l] = a[k - 1][l] * (2 * k - 1) as f64 / (2.0 * x); } }
        else {
            let k = (x * 32.0 + 0.5) as usize; let d = k as f64 * 0.03125 - x; let r = tab.add(k * STRIDE);
            for q in 0..=m { let c = |j: usize| *r.add(q + j); a[q][l] = c(0) + d * (c(1) + d / 2.0 * (c(2) + d / 3.0 * (c(3) + d / 4.0 * (c(4) + d / 5.0 * c(5))))); }
        }
    }
    for k in 0..=m { f[k] = V::new(a[k]); }
}
// R(t,u,v) through order l from b[m] = (-2 rho)^m F_m * prefactor
#[inline(always)]
unsafe fn hermite(t: &Tables, l: usize, x: &[V; 3], b: &[V; LT + 1], out: &mut [V; NR]) {
    macro_rules! line { ($f:ident, $n:expr) => { { let r = $f(x[0], x[1], x[2], &*(b.as_ptr() as *const [V; $n + 1])); out[..tet($n)].copy_from_slice(&r); } } }
    match l { 0 => { out[0] = b[0]; return; } 1 => { line!(rtuv1, 1); return; } 2 => { line!(rtuv2, 2); return; } 3 => { line!(rtuv3, 3); return; } 4 => { line!(rtuv4, 4); return; } 5 => { line!(rtuv5, 5); return; } _ => {} }
    let mut old: [V; NR] = [V::zero(); NR];
    out[0] = b[l];
    for m in (0..l).rev() {
        let n = tet(l - m - 1);
        old[..n].copy_from_slice(&out[..n]);
        out[0] = b[m];
        for i in 1..tet(l - m) {
            let (a, p, q, c) = *t.rec.get_unchecked(i);
            let v = x[a as usize] * *old.get_unchecked(p as usize);
            *out.get_unchecked_mut(i) = if c == 0.0 { v } else { v + old.get_unchecked(q as usize).scale(c) };
        }
    }
}

pub struct Shell { pub center: usize, pub l: usize, pub ao: usize, pub e: Vec<f64>, pub c: Vec<f64>, reach: f64 }
// fitting shells of one l: function index first + m * n + s, n a multiple of the lane width, weight zero on the padding
pub struct Group { l: usize, first: usize, n: usize, x: [Vec<f64>; 3], q: Vec<f64>, atom: Vec<usize> }
pub struct Ctx { shells: Vec<Shell>, groups: Vec<Group>, xyz: Vec<[f64; 3]>, natm: usize, nao: usize, nq: usize, harm: Vec<Vec<(usize, usize, f64)>>, kernel: [f64; 3], threads: usize, fold: Vec<(u32, f64)>, nf: usize, lists: Vec<Vec<Vec<(usize, usize, f64)>>> }

type E1 = [[[f64; LP + 1]; 5]; 5];
fn e1(la: usize, lb: usize, pa: f64, pb: f64, v: f64) -> E1 {
    let mut e = [[[0.0; LP + 1]; 5]; 5];
    e[0][0][0] = 1.0;
    let step = |s: &[f64; LP + 1], x: f64| { let mut o = [0.0; LP + 1]; for t in 0..=LP { o[t] = x * s[t] + if t < LP { (t + 1) as f64 * s[t + 1] } else { 0.0 } + if t > 0 { v * s[t - 1] } else { 0.0 }; } o };
    for i in 0..=la { if i > 0 { e[i][0] = step(&e[i - 1][0], pa); } for j in 1..=lb { e[i][j] = step(&e[i][j - 1], pb); } }
    e
}
// derivative with respect to A - B at a fixed product centre
fn slope(e: &E1, la: usize, lb: usize, al: f64, be: f64) -> E1 {
    let mut o = [[[0.0; LP + 1]; 5]; 5];
    for i in 0..=la { for j in 0..=lb { for t in 0..=LP {
        o[i][j][t] = if i > 0 { -be * i as f64 * e[i - 1][j][t] } else { 0.0 } + if j > 0 { al * j as f64 * e[i][j - 1][t] } else { 0.0 };
    } } }
    o
}
const SECOND: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
struct Prim { p: f64, x: [f64; 3], al: f64, be: f64, mu: f64, big: f64, e: Vec<Vec<f64>> }
// Hermite coefficients of a contracted shell pair: list 0 is the pair, 1..4 its slopes, 4..10 their slopes
struct Pair { nf: usize, l: usize, ab: [f64; 3], same: bool, at: Vec<Vec<(u16, u16)>>, prims: Vec<Prim> }
fn pair(c: &Ctx, a: usize, b: usize, order: usize) -> Pair {
    let (sa, sb) = (&c.shells[a], &c.shells[b]);
    let (ra, rb) = (c.xyz[sa.center], c.xyz[sb.center]);
    let same = sa.center == sb.center;
    let ab = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
    let r2: f64 = ab.iter().map(|x| x * x).sum();
    let (la, lb, na, nb) = (sa.l, sb.l, 2 * sa.l + 1, 2 * sb.l + 1);
    let (nf, nh) = (na * nb, tet(la + lb));
    let lists = if same || order == 0 { 1 } else if order == 1 { 4 } else { 10 };
    let t = tables();
    let fill = |pa: [f64; 3], pb: [f64; 3], v: f64, al: f64, be: f64, k: f64| -> Vec<Vec<f64>> {
        let e: Vec<E1> = (0..3).map(|x| e1(la, lb, pa[x], pb[x], v)).collect();
        let d: Vec<E1> = e.iter().map(|e| slope(e, la, lb, al, be)).collect();
        let dd: Vec<E1> = d.iter().map(|e| slope(e, la, lb, al, be)).collect();
        let mut o = vec![vec![0.0; nh * nf]; lists];
        for &(ca, ma, xa) in &c.harm[la] { for &(cb, mb, xb) in &c.harm[lb] {
            let first = |l: usize| if l == 0 { 0 } else { tet(l - 1) };
            let (p, q, f, w) = (t.code[first(la) + ca], t.code[first(lb) + cb], ma * nb + mb, k * xa * xb);
            for x in 0..=p[0] + q[0] { for y in 0..=p[1] + q[1] { for z in 0..=p[2] + q[2] {
                let h = at(x, y, z) * nf + f;
                let g = |m: &Vec<E1>, k: usize| m[k][p[k]][q[k]][[x, y, z][k]];
                let v = [g(&e, 0), g(&e, 1), g(&e, 2)];
                o[0][h] += w * v[0] * v[1] * v[2];
                if lists > 1 { for i in 0..3 { let mut u = v; u[i] = g(&d, i); o[1 + i][h] += w * u[0] * u[1] * u[2]; } }
                if lists > 4 { for (n, &(i, j)) in SECOND.iter().enumerate() { let mut u = v; if i == j { u[i] = g(&dd, i); } else { u[i] = g(&d, i); u[j] = g(&d, j); } o[4 + n][h] += w * u[0] * u[1] * u[2]; } }
            } } }
        } }
        o
    };
    let probe = if same { [0.0; 3] } else { [0.731, -0.417, 0.593] };
    let at: Vec<Vec<(u16, u16)>> = fill([-0.377 * probe[0], -1.21 * probe[1], -0.83 * probe[2]], probe, 0.37, 0.41, 0.59, 1.0).iter()
        .map(|m| (0..nh * nf).filter(|&k| m[k].abs() > 1e-13).map(|k| ((k / nf) as u16, (k % nf) as u16)).collect()).collect();
    let mut prims = Vec::new();
    for (i, &x) in sa.e.iter().enumerate() { for (j, &y) in sb.e.iter().enumerate() {
        let p = x + y; let mu = x * y / p;
        if mu * r2 > 60.0 { continue; }
        let (al, be, k) = (x / p, y / p, (-mu * r2).exp() * sa.c[i] * sb.c[j] / p);
        let pa = [-be * ab[0], -be * ab[1], -be * ab[2]]; let pb = [al * ab[0], al * ab[1], al * ab[2]];
        let m = fill(pa, pb, 0.5 / p, al, be, k);
        let big = m[0].iter().fold(0.0f64, |s, v| s.max(v.abs()));
        let e = m.iter().zip(&at).map(|(m, l)| l.iter().map(|&(h, f)| m[h as usize * nf + f as usize]).collect()).collect();
        prims.push(Prim { p, x: [al * ra[0] + be * rb[0], al * ra[1] + be * rb[1], al * ra[2] + be * rb[2]], al, be, mu: -2.0 * mu, big, e });
    } }
    prims.sort_by(|a, b| b.big.partial_cmp(&a.big).unwrap());
    Pair { nf, l: la + lb, ab, same, at, prims }
}
// R through order l between one pair primitive and one lane group of fitting shells
#[inline(always)]
unsafe fn coulomb(c: &Ctx, t: &Tables, p: &Prim, g: &Group, s: usize, l: usize, r: &mut [V; NR]) {
    let q = V::load(g.q.as_ptr().add(s));
    let pv = V::splat(p.p);
    let inv = V::splat(1.0) / (pv + q);
    let rho = pv * q * inv;
    let x = [V::splat(p.x[0]) - V::load(g.x[0].as_ptr().add(s)), V::splat(p.x[1]) - V::load(g.x[1].as_ptr().add(s)), V::splat(p.x[2]) - V::load(g.x[2].as_ptr().add(s))];
    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    let pre = inv.sqrt() * (V::splat(TWO_PI_52) / q);
    let mut b = [V::zero(); LT + 1];
    let mut add = |w: V, rho: V| {
        let mut f = [V::zero(); LT + 1];
        boys(t.boys.as_ptr(), rho * r2, l, &mut f);
        let (mut s, d) = (w, rho.scale(-2.0));
        for m in 0..=l { b[m] += f[m] * s; s = s * d; }
    };
    if c.kernel[0] != 0.0 { add(pre.scale(c.kernel[0]), rho); }
    if c.kernel[1] != 0.0 {
        let w2 = V::splat(c.kernel[2] * c.kernel[2]);
        let y = w2 / (rho + w2);
        add(pre.scale(c.kernel[1]) * y.sqrt(), rho * y);
    }
    hermite(t, l, &x, &b, r);
}
fn parallel<S: Send, F: Fn(&mut S, usize) + Sync>(threads: usize, tasks: usize, make: impl Fn() -> S + Sync, work: F) -> Vec<S> {
    let next = AtomicUsize::new(0);
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.max(1)).map(|_| sc.spawn(|| { let mut s = make(); loop { let k = next.fetch_add(1, Ordering::Relaxed); if k >= tasks { break; } work(&mut s, k); } s })).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

/// (mn|Q) for whole shell pairs. rows[k] is the first output row of pair k; a pair writes nf rows, one per fitting function.
unsafe fn integrals(c: &Ctx, pairs: &[[u32; 2]], rows: &[usize], out: *mut f64) {
    let t = tables();
    let out = out as usize;
    parallel(c.threads, pairs.len(), Vec::new, |o: &mut Vec<f64>, k| {
        let p = pair(c, pairs[k][0] as usize, pairs[k][1] as usize, 0);
        o.clear(); o.resize(p.nf * c.nq, 0.0);
        let mut r = [V::zero(); NR];
        let mut h = vec![V::zero(); tet(LP) * 13];
        for g in &c.groups {
            let (nm, harm) = (2 * g.l + 1, &c.harm[g.l]);
            let (nc, nh) = ((g.l + 1) * (g.l + 2) / 2, tet(p.l));
            let sum = &t.sum[g.l];
            let mut s = 0;
            while s < g.n {
                let scale = lane_scale(g, s);
                for q in &p.prims {
                    if q.big < 1e-16 { break; }
                    coulomb(c, t, q, g, s, p.l + g.l, &mut r);
                    for x in h[..nh * nm].iter_mut() { *x = V::zero(); }
                    for a in 0..nh { let (row, idx) = (&mut h[a * nm..(a + 1) * nm], &sum[a * nc..(a + 1) * nc]);
                        for &(i, m, w) in harm { row[m] += r[idx[i] as usize].scale(w); } }
                    for (&(a, f), &w) in p.at[0].iter().zip(&q.e[0]) {
                        let w = scale.scale(w);
                        for m in 0..nm { let z = o.as_mut_ptr().add(f as usize * c.nq + g.first + m * g.n + s); V::load(z).fma(w, h[a as usize * nm + m]).store(z); }
                    }
                }
                s += N;
            }
        }
        for f in 0..p.nf {
            let z = std::slice::from_raw_parts_mut((out as *mut f64).add((rows[k] + f) * c.nf), c.nf);
            z.fill(0.0);
            for (&(q, w), &v) in c.fold.iter().zip(&o[f * c.nq..(f + 1) * c.nq]) { z[q as usize] += w * v; }
        }
    });
}
#[inline(always)] unsafe fn lane_scale(g: &Group, s: usize) -> V { // (-1)^l / (2q)^l
    let d = V::splat(-0.5) / V::load(g.q.as_ptr().add(s));
    let mut v = V::splat(1.0);
    for _ in 0..g.l { v = v * d; }
    v
}

pub struct Exchange<'a> { m: &'a [f64], c: &'a [f64], o: usize, w: f64 } // m[n][j][Q], c[n][j]
struct Acc { g: Vec<f64>, h: Vec<f64>, gam: Vec<f64> }
/// First (and second) derivatives of sum G(mn,Q) (mn|Q) with G = d(mn) fit(Q) + sum w m(m j Q) c(n j).
unsafe fn derivatives(c: &Ctx, pairs: &[[u32; 2]], d: &[f64], fit: &[f64], ex: &[Exchange], second: bool, g: &mut [f64], hess: &mut [f64]) {
    let t = tables();
    let n3 = 3 * c.natm;
    let done = parallel(c.threads, pairs.len(), || Acc { g: vec![0.0; n3], h: vec![0.0; if second { n3 * n3 } else { 0 }], gam: Vec::new() }, |acc, k| {
        let (a, b) = (pairs[k][0] as usize, pairs[k][1] as usize);
        let p = pair(c, a, b, 1 + second as usize);
        let (sa, sb) = (&c.shells[a], &c.shells[b]);
        let (na, nb, nq) = (2 * sa.l + 1, 2 * sb.l + 1, c.nq);
        acc.gam.clear(); acc.gam.resize(p.nf * nq, 0.0);
        let twice = if a == b { 1.0 } else { 2.0 };
        let mut top = 0.0f64;
        for i in 0..na { for j in 0..nb {
            let row = &mut acc.gam[(i * nb + j) * nq..(i * nb + j + 1) * nq];
            let (m, n) = (sa.ao + i, sb.ao + j);
            let x = twice * d[m * c.nao + n];
            if x != 0.0 { axpy(x, fit, row); }
            for e in ex { for o in 0..e.o { axpy(twice * e.w * e.c[n * e.o + o], &e.m[(m * e.o + o) * nq..(m * e.o + o + 1) * nq], row); } }
            for v in row.iter() { top = top.max(v.abs()); }
        } }
        let (ca, cb) = (3 * sa.center, 3 * sb.center);
        let mut r = [V::zero(); NR];
        let mut w = vec![V::zero(); p.nf * 28];
        let lists = p.at.len();
        let mut dens = vec![V::zero(); lists * tet(LP + 6)];
        for gr in &c.groups {
            let (nc, harm, sum) = ((gr.l + 1) * (gr.l + 2) / 2, &c.harm[gr.l], &t.sum[gr.l]);
            let (lt, mut s) = (p.l + gr.l, 0);
            let nr = tet(lt);
            while s < gr.n {
                let scale = lane_scale(gr, s);
                for x in w[..p.nf * nc].iter_mut() { *x = V::zero(); }
                for f in 0..p.nf { for &(i, m, x) in harm { w[f * nc + i] += V::load(acc.gam.as_ptr().add(f * nq + gr.first + m * gr.n + s)).scale(x); } }
                for x in w[..p.nf * nc].iter_mut() { *x = *x * scale; }
                let (mut ga, mut gq, mut hs) = ([V::zero(); 3], [V::zero(); 3], [[V::zero(); 9]; 6]); // hs: aa ab bb aq bq qq
                for q in &p.prims {
                    if q.big * top < 1e-14 { break; }
                    coulomb(c, t, q, gr, s, lt + 1 + second as usize, &mut r);
                    for x in dens[..lists * nr].iter_mut() { *x = V::zero(); }
                    for z in 0..lists {
                        let o = &mut dens[z * nr..(z + 1) * nr];
                        for (&(h, f), &e) in p.at[z].iter().zip(&q.e[z]) {
                            let (idx, src, e) = (&sum[h as usize * nc..(h as usize + 1) * nc], &w[f as usize * nc..(f as usize + 1) * nc], V::splat(e));
                            for i in 0..nc { let y = o.get_unchecked_mut(idx[i] as usize); *y = y.fma(e, src[i]); }
                        }
                    }
                    let dot = |z: usize| { let mut v = V::zero(); for m in 0..nr { v = v.fma(dens[z * nr + m], r[m]); } v };
                    let raise = |z: usize, x: usize| { let mut v = V::zero(); for m in 0..nr { v = v.fma(dens[z * nr + m], r[t.up[m][x] as usize]); } v };
                    let mut f = [V::zero(); 3];
                    for x in 0..3 { f[x] = raise(0, x); gq[x] = gq[x] - f[x]; }
                    let mut u = [V::zero(); 3];
                    let mut en = V::zero();
                    if !p.same {
                        en = dot(0);
                        for x in 0..3 { u[x] = dot(1 + x); }
                        for x in 0..3 { ga[x] += f[x].scale(q.al) + u[x] + en.scale(q.mu * p.ab[x]); }
                    }
                    if second {
                        for x in 0..3 { for y in 0..3 {
                            let k = 3 * x + y;
                            let mut v = V::zero();
                            for m in 0..nr { v = v.fma(dens[m], r[t.up[t.up[m][x] as usize][y] as usize]); }
                            hs[5][k] += v;
                            if p.same { continue; }
                            let (z, i, j) = { let (i, j) = (x.min(y), x.max(y)); (SECOND.iter().position(|s| *s == (i, j)).unwrap(), i, j) };
                            // d/dP d/dX(y), d/dX(x) d/dP, d/dX d/dX including the Gaussian prefactor
                            let px = raise(1 + y, x) + f[x].scale(q.mu * p.ab[y]);
                            let xp = raise(1 + x, y) + f[y].scale(q.mu * p.ab[x]);
                            let xx = dot(4 + z) + u[j].scale(q.mu * p.ab[i]) + u[i].scale(q.mu * p.ab[j]) + en.scale(q.mu * q.mu * p.ab[i] * p.ab[j] + if i == j { q.mu } else { 0.0 });
                            hs[0][k] += v.scale(q.al * q.al) + (px + xp).scale(q.al) + xx;
                            hs[1][k] += v.scale(q.al * q.be) - px.scale(q.al) + xp.scale(q.be) - xx;
                            hs[2][k] += v.scale(q.be * q.be) - (px + xp).scale(q.be) + xx;
                            hs[3][k] = hs[3][k] - v.scale(q.al) - xp;
                            hs[4][k] = hs[4][k] - v.scale(q.be) + xp;
                        } }
                    }
                }
                for x in 0..3 {
                    let (va, vq) = (ga[x].arr(), gq[x].arr());
                    for l in 0..N { let cq = 3 * gr.atom[s + l]; acc.g[cq + x] += vq[l]; if p.same { acc.g[ca + x] -= vq[l]; } else { acc.g[ca + x] += va[l]; acc.g[cb + x] -= va[l] + vq[l]; } }
                }
                if second { for x in 0..3 { for y in 0..3 {
                    let k = 3 * x + y;
                    let v: Vec<[f64; N]> = hs.iter().map(|h| h[k].arr()).collect();
                    for l in 0..N {
                        let cq = 3 * gr.atom[s + l];
                        let mut add = |i: usize, j: usize, z: f64| acc.h[(i + x) * n3 + j + y] += z;
                        let qq = v[5][l];
                        add(cq, cq, qq);
                        if p.same { add(ca, ca, qq); add(ca, cq, -qq); add(cq, ca, -qq); continue; }
                        add(ca, ca, v[0][l]); add(ca, cb, v[1][l]); add(cb, cb, v[2][l]); add(ca, cq, v[3][l]); add(cb, cq, v[4][l]);
                        let k2 = 3 * y + x; // transposed blocks
                        let t = |z: usize| hs[z][k2].arr()[l];
                        add(cb, ca, t(1)); add(cq, ca, t(3)); add(cq, cb, t(4));
                    }
                } } }
                s += N;
            }
        }
    });
    for a in done { for (x, y) in g.iter_mut().zip(&a.g) { *x += y; } for (x, y) in hess.iter_mut().zip(&a.h) { *x += y; } }
}
#[inline(always)] unsafe fn axpy(a: f64, x: &[f64], y: &mut [f64]) {
    let v = V::splat(a); let n = y.len(); let mut k = 0;
    while k + N <= n { let p = y.as_mut_ptr().add(k); V::load(p).fma(v, V::load(x.as_ptr().add(k))).store(p); k += N; }
    while k < n { y[k] += a * x[k]; k += 1; }
}

#[repr(C)] pub struct Input { natm: usize, nshell: usize, nao: usize, naux: usize, nq: usize, nf: usize, threads: usize,
    col: *const u32, weight: *const f64, xyz: *const f64, shell: *const i32, exps: *const f64, coef: *const f64, aux: *const i32, auxe: *const f64, harm: *const f64, kernel: [f64; 3] }
/// shell rows: atom, l, first AO, number of primitives, offset. aux rows: atom, l; sorted by l, padded per l.
#[no_mangle] pub unsafe extern "C" fn fitted_open(i: *const Input) -> *mut Ctx {
    let i = &*i;
    let s = |p: *const i32, n: usize| std::slice::from_raw_parts(p, n);
    let xyz: Vec<[f64; 3]> = (0..i.natm).map(|k| [*i.xyz.add(3 * k), *i.xyz.add(3 * k + 1), *i.xyz.add(3 * k + 2)]).collect();
    let shells = s(i.shell, 5 * i.nshell).chunks(5).map(|r| { let (n, o) = (r[3] as usize, r[4] as usize);
        let (e, c) = (std::slice::from_raw_parts(i.exps.add(o), n).to_vec(), std::slice::from_raw_parts(i.coef.add(o), n).to_vec());
        Shell { center: r[0] as usize, l: r[1] as usize, ao: r[2] as usize, reach: reach(r[1] as usize, &e, &c), e, c } }).collect();
    let mut harm = Vec::new(); // dense (cartesian, spherical) tables for l = 0..6
    let mut p = i.harm;
    for l in 0..=6usize { let (nc, nm) = ((l + 1) * (l + 2) / 2, 2 * l + 1); let mut h = Vec::new();
        for a in 0..nc { for m in 0..nm { let v = *p.add(a * nm + m); if v != 0.0 { h.push((a, m, v)); } } } harm.push(h); p = p.add(nc * nm); }
    let aux = s(i.aux, 2 * i.naux);
    let mut groups: Vec<Group> = Vec::new(); let (mut k, mut first) = (0, 0);
    while k < i.naux {
        let l = aux[2 * k + 1]; let mut e = k; while e < i.naux && aux[2 * e + 1] == l { e += 1; }
        let at: Vec<usize> = (k..e).map(|j| aux[2 * j] as usize).collect();
        groups.push(Group { l: l as usize, first, n: e - k, x: [0, 1, 2].map(|x| at.iter().map(|&a| xyz[a][x]).collect()), q: std::slice::from_raw_parts(i.auxe.add(k), e - k).to_vec(), atom: at });
        first += (e - k) * (2 * l as usize + 1); k = e;
    }
    let lists = harm.iter().take(5).enumerate().map(|(l, h): (usize, &Vec<(usize, usize, f64)>)| derivative_lists(h, l)).collect();
    Box::into_raw(Box::new(Ctx { lists, shells, groups, xyz, natm: i.natm, nao: i.nao, nq: i.nq, harm, kernel: i.kernel, threads: i.threads, nf: i.nf,
        fold: (0..i.nq).map(|k| (*i.col.add(k), *i.weight.add(k))).collect() }))
}
#[no_mangle] pub unsafe extern "C" fn fitted_close(c: *mut Ctx) { drop(Box::from_raw(c)); }
#[no_mangle] pub extern "C" fn fitted_lanes() -> usize { N }
#[no_mangle] pub unsafe extern "C" fn fitted_integrals(c: *const Ctx, n: usize, pairs: *const u32, rows: *const usize, out: *mut f64) {
    integrals(&*c, std::slice::from_raw_parts(pairs as *const [u32; 2], n), std::slice::from_raw_parts(rows, n), out);
}
/// sets: number of exchange parts, each (m, c, occupied, weight). hess null: gradient only.
#[no_mangle] pub unsafe extern "C" fn fitted_derivatives(c: *const Ctx, n: usize, pairs: *const u32, d: *const f64, fit: *const f64, sets: usize, m: *const *const f64, co: *const *const f64, o: *const usize, w: *const f64, g: *mut f64, hess: *mut f64) {
    let c = &*c; let r = std::slice::from_raw_parts::<f64>;
    let ex: Vec<Exchange> = (0..sets).map(|k| { let o = *o.add(k); Exchange { m: r(*m.add(k), c.nao * o * c.nq), c: r(*co.add(k), c.nao * o), o, w: *w.add(k) } }).collect();
    let n3 = 3 * c.natm;
    let h = if hess.is_null() { &mut [][..] } else { std::slice::from_raw_parts_mut(hess, n3 * n3) };
    derivatives(c, std::slice::from_raw_parts(pairs as *const [u32; 2], n), r(d, c.nao * c.nao), r(fit, c.nq), &ex, !hess.is_null(), std::slice::from_raw_parts_mut(g, n3), h);
}
