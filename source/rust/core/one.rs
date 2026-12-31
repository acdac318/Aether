// Overlap, kinetic energy, nuclear attraction, dipole integrals and one-electron gradients.
const PI_32: f64 = 5.568327996831708;
impl Ctx {
    pub fn one(&self, s: &mut [f64], t: &mut [f64], v: &mut [f64], dip: &mut [f64]) {
        let n = self.nao;
        for p in &self.pairs {
            if p.kind == 3 { self.one_gen(p, s, t, v, dip); continue; }
            let lab = p.aos(&self.shells);
            let nf = lab.len();
            let mut acc = [[0.0; 16]; 6];
            for i in 0..p.n { unsafe {
                let d = p.dat(i, false, true);
                let pp = *p.f(FP).add(i);
                let c0 = PI_32 / pp.sqrt();
                let r = [*p.f(FX).add(i), *p.f(FX + 1).add(i), *p.f(FX + 2).add(i)];
                let mut hs = [V::zero(); 10];
                hs[0] = V::splat(c0);
                add(p.kind, &hs, &d, &mut acc[0]);
                for k in 0..3 {
                    let mut h = [V::zero(); 10];
                    h[0] = V::splat(c0 * r[k]);
                    if p.kind > 0 { h[k + 1] = V::splat(c0); }
                    add(p.kind, &h, &d, &mut acc[3 + k]);
                }
                let mut hv = [0.0; 10];
                let nh = [1, 4, 10][p.kind];
                let mut k = 0;
                while k < self.q.len() {
                    let (z, x) = self.nuclei(k, &r);
                    let f = self.shifted(p.kind, pp, &x);
                    for h in 0..nh { hv[h] += (z * f[h]).sum(); }
                    k += N;
                }
                let mut hh = [V::zero(); 10];
                for h in 0..nh { hh[h] = V::splat(-2.0 * core::f64::consts::PI * hv[h]); }
                add(p.kind, &hh, &d, &mut acc[2]);
                // kinetic energy = -1/2 Laplacian of the overlap in A-B
                self.kinetic(p, i, None, None, &mut acc[1], &mut [0.0; 3]);
            } }
            for m in 0..nf { let (a, b) = lab[m];
                if a == NONE || b == NONE { continue; }
                for (k, o) in [&mut *s, &mut *t, &mut *v].into_iter().enumerate() { o[a * n + b] = acc[k][m]; o[b * n + a] = acc[k][m]; }
                for k in 0..3 { dip[k * n * n + a * n + b] = acc[3 + k][m]; dip[k * n * n + b * n + a] = acc[3 + k][m]; }
            }
        }
    }
    #[inline(always)] fn nuclei(&self, k: usize, r: &[f64; 3]) -> (V, [V; 3]) {
        let mut z = [0.0; N];
        let mut x = [[0.0; N]; 3];
        for l in 0..N { if k + l < self.q.len() { z[l] = self.q[k + l]; for t in 0..3 { x[t][l] = r[t] - self.xyz[k + l][t]; } } }
        (V::new(z), [V::new(x[0]), V::new(x[1]), V::new(x[2])])
    }
    #[inline(always)] unsafe fn shifted(&self, order: usize, p: f64, x: &[V; 3]) -> [V; 20] {
        let mut o = [V::zero(); 20];
        let t = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).scale(p);
        let f = -2.0 * p;
        macro_rules! go { ($m:expr, $r:ident) => {{ let mut b = boys::<$m>(self.tab.as_ptr(), t); let mut s = 1.0; for m in 1..$m { s *= f; b[m] = b[m].scale(s); }
            let r = $r(x[0], x[1], x[2], &b); for k in 0..r.len() { o[k] = r[k]; } }} }
        match order { 0 => go!(1, rtuv0), 1 => go!(2, rtuv1), 2 => go!(3, rtuv2), _ => go!(4, rtuv3) }
        o
    }
    // With densities (T weight, S weight) accumulate d/d(A-B), otherwise add kinetic integrals.
    unsafe fn kinetic(&self, p: &Pair, i: usize, gt: Option<&[f64; 16]>, gs: Option<&[f64; 16]>, out: &mut [f64; 16], g: &mut [f64; 3]) -> f64 {
        let pp = *p.f(FP).add(i);
        let (ea, eb) = (*p.f(FAL).add(i) * pp, *p.f(FBE).add(i) * pp);
        let mu = ea * eb / pp;
        let r2 = p.ab[0] * p.ab[0] + p.ab[1] * p.ab[1] + p.ab[2] * p.ab[2];
        let c0 = PI_32 / pp.sqrt();
        let mut b = [[V::zero(); 4]; 2];
        let mut f = c0;
        for m in 0..4 { b[0][m] = V::splat(f * mu * (3.0 + 2.0 * m as f64 - 2.0 * mu * r2)); b[1][m] = V::splat(f); f *= -2.0 * mu; }
        let x = [V::splat(p.ab[0]), V::splat(p.ab[1]), V::splat(p.ab[2])];
        let w = [*p.f(FW).add(i), *p.f(FW + 1).add(i) * 0.5 / ea, -*p.f(FW + 2).add(i) * 0.5 / eb, -*p.f(FW + 3).add(i) * 0.25 / (ea * eb)];
        let r = rtuv3(x[0], x[1], x[2], &b[0]);
        let code = |m: usize| -> (usize, f64) { match p.kind { 0 => (0, w[0]), 1 => if m == 0 { (0, w[0]) } else { (m, w[1]) },
            _ => { let (a, b) = (m / 4, m % 4); if a == 0 && b == 0 { (0, w[0]) } else if b == 0 { (a, w[1]) } else if a == 0 { (b, w[2]) } else { (D2[a - 1][b - 1], w[3]) } } } };
        let nf = NFUN[p.kind];
        let mut e = 0.0;
        match (gt, gs) {
            (Some(gt), Some(gs)) => {
                let q = rtuv3(x[0], x[1], x[2], &b[1]);
                for m in 0..nf { let (h, c) = code(m);
                    e += c * gt[m] * r[h].arr()[0];
                    for t in 0..3 { let u = UP[h][t] as usize; g[t] += c * (gt[m] * r[u].arr()[0] + gs[m] * q[u].arr()[0]); } }
            }
            _ => for m in 0..nf { let (h, c) = code(m); out[m] += c * r[h].arr()[0]; }
        }
        e
    }
    // sum_ij Pt_ij dT_ij + Pv_ij dV_ij - W_ij dS_ij with V the attraction of a negative unit charge.
    // Electrons: Pt = Pv = P. A nucleus of mass m: Pt = P / m, Pv = -P. External charges receive their own derivatives.
    pub fn grad1(&self, pt: &[f64], pv: &[f64], w: &[f64], g: &mut [f64]) {
        let n = self.nao;
        for p in &self.pairs {
            if p.kind == 3 { self.grad1_gen(p, pt, pv, w, g); continue; }
            let lab = p.aos(&self.shells);
            let nf = lab.len();
            let deg = if p.a == p.b { 1.0 } else { 2.0 };
            let (mut gt, mut gs) = ([0.0; 16], [0.0; 16]);
            let mut c = [V::zero(); 16];
            for m in 0..nf { if lab[m].0 == NONE || lab[m].1 == NONE { continue; } let k = lab[m].0 * n + lab[m].1; gt[m] = deg * pt[k]; gs[m] = -deg * w[k]; c[m] = V::splat(deg * pv[k]); }
            let (a, b) = (self.shells[p.a].center, self.shells[p.b].center);
            for i in 0..p.n { unsafe {
                let pp = *p.f(FP).add(i);
                let mut u = [0.0; 3];
                if !p.same { self.kinetic(p, i, Some(&gt), Some(&gs), &mut [0.0; 16], &mut u);
                    // K = exp(-mu R^2) is carried by the weights; restore its derivative through rtuv
                }
                let d = p.dat(i, false, true);
                let (h, sp, nh, nl) = folds(p.kind, &c, &d);
                let r = [*p.f(FX).add(i), *p.f(FX + 1).add(i), *p.f(FX + 2).add(i)];
                let (mut f, mut e) = ([0.0; 3], 0.0);
                let mut k = 0;
                while k < self.q.len() {
                    let (z, x) = self.nuclei(k, &r);
                    let rr = self.shifted(p.kind + 1, pp, &x);
                    let zz = z.scale(-2.0 * core::f64::consts::PI);
                    let mut fk = [V::zero(); 3];
                    let mut ek = V::zero();
                    let mut sk = [V::zero(); 3];
                    for m in 0..nh { ek += h[m] * rr[m]; for t in 0..3 { fk[t] += h[m] * rr[UP[m][t] as usize]; } }
                    if !p.same { for t in 0..3 { for m in 0..nl { sk[t] += sp[t][m] * rr[m]; } u[t] += (sk[t] * zz).sum(); } }
                    e += (ek * zz).sum();
                    for t in 0..3 { let a = (fk[t] * zz).arr(); for l in 0..N { if k + l < self.q.len() { g[3 * (k + l) + t] -= a[l]; f[t] += a[l]; } } }
                    k += N;
                }
                let (al, be) = (*p.f(FAL).add(i), *p.f(FBE).add(i));
                for t in 0..3 {
                    let y = u[t] - 2.0 * al * be * pp * p.ab[t] * e;
                    g[3 * a + t] += al * f[t] + y;
                    g[3 * b + t] += be * f[t] - y;
                }
            } }
        }
    }
}
#[inline(always)] unsafe fn add(kind: usize, h: &[V; 10], d: &Dat, out: &mut [f64; 16]) {
    let mut o = [V::zero(); 16];
    match kind {
        0 => { let mut t = [V::zero(); 1]; Ss::expand(&[h[0]], d, &mut t); o[0] = t[0]; }
        1 => { let mut t = [V::zero(); 4]; Ls::expand(&[h[0], h[1], h[2], h[3]], d, &mut t); o[..4].copy_from_slice(&t); }
        _ => Ll::expand(h, d, &mut o),
    }
    for m in 0..NFUN[kind] { out[m] += o[m].arr()[0]; }
}
#[inline(always)] unsafe fn folds(kind: usize, c: &[V; 16], d: &Dat) -> ([V; 10], [[V; 4]; 3], usize, usize) {
    let mut h = [V::zero(); 10];
    let mut s = [[V::zero(); 4]; 3];
    match kind {
        0 => { h[0] = Ss::fold(&[c[0]], d)[0]; (h, s, 1, 0) }
        1 => { let x = [c[0], c[1], c[2], c[3]]; h[..4].copy_from_slice(&Ls::fold(&x, d)); let t = Ls::split(&x, d); for k in 0..3 { s[k][0] = t[k][0]; } (h, s, 4, 1) }
        _ => { h = Ll::fold(c, d); s = Ll::split(c, d); (h, s, 10, 4) }
    }
}

// One-electron terms of pairs with d or f shells
type S1 = [[f64; 8]; 6];
impl Ctx {
    // 1D overlaps s[l][l'] and kinetic integrals k[l][l'] for l <= la + 1
    fn line(&self, p: &Pair, i: usize, x: usize, la: usize, lb: usize) -> (S1, S1, f64) { unsafe {
        let pp = *p.f(FP).add(i);
        let (pa, pb, v) = (*p.f(FA + x).add(i), *p.f(FB + x).add(i), *p.f(FV).add(i));
        let b = *p.f(FBE).add(i) * pp;
        let mut s: S1 = [[0.0; 8]; 6];
        s[0][0] = (core::f64::consts::PI / pp).sqrt();
        for l in 0..=la + 1 {
            if l > 0 { s[l][0] = pa * s[l - 1][0] + if l > 1 { v * (l - 1) as f64 * s[l - 2][0] } else { 0.0 }; }
            for m in 1..=lb + 2 { s[l][m] = pb * s[l][m - 1] + v * (if l > 0 { l as f64 * s[l - 1][m - 1] } else { 0.0 } + if m > 1 { (m - 1) as f64 * s[l][m - 2] } else { 0.0 }); }
        }
        let mut k: S1 = [[0.0; 8]; 6];
        for l in 0..=la + 1 { for m in 0..=lb { k[l][m] = b * (2 * m + 1) as f64 * s[l][m] - 2.0 * b * b * s[l][m + 2] - if m > 1 { 0.5 * (m * (m - 1)) as f64 * s[l][m - 2] } else { 0.0 }; } }
        (s, k, *p.f(FAL).add(i) * pp)
    } }
    fn one_gen(&self, p: &Pair, so: &mut [f64], to: &mut [f64], vo: &mut [f64], dip: &mut [f64]) { unsafe {
        let g = p.g.as_ref().unwrap();
        let t = tables();
        let n = self.nao;
        let (sa, sb) = (&self.shells[p.a], &self.shells[p.b]);
        let mut acc = vec![[0.0f64; 6]; g.nf];
        let mut r: [V; NRT + 120] = uninit();
        let mut b: [V; LT + 2] = uninit();
        for i in 0..p.n {
            let pp = *p.f(FP).add(i);
            let c0 = PI_32 / pp.sqrt();
            let x = [*p.f(FX).add(i), *p.f(FX + 1).add(i), *p.f(FX + 2).add(i)];
            let mut hv = [0.0; HM];
            let mut k = 0;
            while k < self.q.len() {
                let (z, y) = self.nuclei(k, &x);
                boys_any(self.tab.as_ptr(), (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).scale(pp), g.l, &mut b);
                let mut s = 1.0;
                for m in 1..=g.l { s *= -2.0 * pp; b[m] = b[m].scale(s); }
                hermite_all(t, g.l, &y, &b, &mut r);
                for h in 0..g.nh { hv[h] -= 2.0 * core::f64::consts::PI * (z * r[h]).sum(); }
                k += N;
            }
            let e = g.e.bra.as_ptr().add(i * g.e.at.len());
            for (m, &(h, f)) in g.e.at.iter().enumerate() {
                let (h, o, v) = (h as usize, &mut acc[f as usize], *e.add(m));
                o[2] += v * hv[h];
                if h == 0 { o[0] += v * c0; for k in 0..3 { o[3 + k] += v * c0 * x[k]; } } else if h < 4 { o[2 + h] += v * c0; }
            }
            let l: Vec<_> = (0..3).map(|k| self.line(p, i, k, sa.lmax(), sb.lmax())).collect();
            let kk = *p.f(FK).add(i) * pp; // exp(-mu R^2)
            let (ia, ib) = (*p.f(FI).add(i) as usize / 64, *p.f(FI).add(i) as usize % 64);
            let mut f = 0;
            for a in &sa.f { for b in &sb.f {
                let c = kk * a.c[ia] * b.c[ib];
                for (u, xu) in &a.t { for (w, xw) in &b.t {
                    let q = |k: usize| (l[k].0[u[k] as usize][w[k] as usize], l[k].1[u[k] as usize][w[k] as usize]);
                    let (x, y, z) = (q(0), q(1), q(2));
                    acc[f][1] += c * xu * xw * (x.1 * y.0 * z.0 + x.0 * y.1 * z.0 + x.0 * y.0 * z.1);
                } }
                f += 1;
            } }
        }
        for (f, &(a, b)) in g.ao.iter().enumerate() {
            let (a, b) = (a as usize, b as usize);
            for (k, o) in [&mut *so, &mut *to, &mut *vo].into_iter().enumerate() { o[a * n + b] = acc[f][k]; o[b * n + a] = acc[f][k]; }
            for k in 0..3 { dip[k * n * n + a * n + b] = acc[f][3 + k]; dip[k * n * n + b * n + a] = acc[f][3 + k]; }
        }
    } }
    fn grad1_gen(&self, p: &Pair, pt: &[f64], pv: &[f64], w: &[f64], out: &mut [f64]) { unsafe {
        let g = p.g.as_ref().unwrap();
        let t = tables();
        let n = self.nao;
        let (sa, sb) = (&self.shells[p.a], &self.shells[p.b]);
        let deg = if p.a == p.b { 1.0 } else { 2.0 };
        let gt: Vec<f64> = g.ao.iter().map(|&(a, b)| deg * pt[a as usize * n + b as usize]).collect();
        let gv: Vec<f64> = g.ao.iter().map(|&(a, b)| deg * pv[a as usize * n + b as usize]).collect();
        let gs: Vec<f64> = g.ao.iter().map(|&(a, b)| -deg * w[a as usize * n + b as usize]).collect();
        let mut r: [V; NRT + 120] = uninit();
        let mut b: [V; LT + 2] = uninit();
        for i in 0..p.n {
            let pp = *p.f(FP).add(i);
            let (al, be) = (*p.f(FAL).add(i), *p.f(FBE).add(i));
            let mu = al * be * pp;
            let c0 = PI_32 / pp.sqrt();
            let x = [*p.f(FX).add(i), *p.f(FX + 1).add(i), *p.f(FX + 2).add(i)];
            let mut d = [0.0; HM];
            let e = g.e.bra.as_ptr().add(i * g.e.at.len());
            let mut ov = 0.0;
            for (m, &(h, f)) in g.e.at.iter().enumerate() { d[h as usize] += *e.add(m) * gv[f as usize]; if h == 0 { ov += *e.add(m) * gs[f as usize]; } }
            let mut sp = vec![[0.0; 3]; g.nl.max(1)];
            let mut u = [0.0; 3];
            if !p.same {
                for k in 0..3 { let s = &g.s[k]; let e = s.bra.as_ptr().add(i * s.at.len());
                    for (m, &(h, f)) in s.at.iter().enumerate() { sp[h as usize][k] += *e.add(m) * gv[f as usize]; if h == 0 { u[k] += c0 * *e.add(m) * gs[f as usize]; } } }
                for k in 0..3 { u[k] -= 2.0 * mu * p.ab[k] * c0 * ov; }
                // kinetic energy: derivative of the 1D factors on centre A
                let l: Vec<_> = (0..3).map(|k| self.line(p, i, k, sa.lmax(), sb.lmax())).collect();
                let kk = *p.f(FK).add(i) * pp;
                let (ia, ib) = (*p.f(FI).add(i) as usize / 64, *p.f(FI).add(i) as usize % 64);
                let mut f = 0;
                for a in &sa.f { for b in &sb.f {
                    let c = kk * a.c[ia] * b.c[ib] * gt[f];
                    for (ua, xu) in &a.t { for (wb, xw) in &b.t {
                        let c = c * xu * xw;
                        let v = |k: usize| { let (s, q, ea) = &l[k]; let (i, j) = (ua[k] as usize, wb[k] as usize);
                            let d = |m: &S1| 2.0 * ea * m[i + 1][j] - if i > 0 { i as f64 * m[i - 1][j] } else { 0.0 };
                            [s[i][j], q[i][j], d(s), d(q)] };
                        let (x, y, z) = (v(0), v(1), v(2));
                        let grad = |a: &[f64; 4], b: &[f64; 4], c: &[f64; 4]| a[3] * b[0] * c[0] + a[2] * (b[1] * c[0] + b[0] * c[1]);
                        u[0] += c * grad(&x, &y, &z); u[1] += c * grad(&y, &x, &z); u[2] += c * grad(&z, &x, &y);
                    } }
                    f += 1;
                } }
            }
            let (mut f, mut en) = ([0.0; 3], 0.0);
            let mut k = 0;
            while k < self.q.len() {
                let (z, y) = self.nuclei(k, &x);
                boys_any(self.tab.as_ptr(), (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).scale(pp), g.l + 1, &mut b);
                let mut s = 1.0;
                for m in 1..=g.l + 1 { s *= -2.0 * pp; b[m] = b[m].scale(s); }
                hermite_all(t, g.l + 1, &y, &b, &mut r);
                let zz = z.scale(-2.0 * core::f64::consts::PI);
                let mut fk = [V::zero(); 3];
                for h in 0..g.nh { en += d[h] * (r[h] * zz).sum(); for m in 0..3 { fk[m] += r[t.up[h][m] as usize].scale(d[h]); } }
                if !p.same { for h in 0..g.nl { for m in 0..3 { u[m] += sp[h][m] * (r[h] * zz).sum(); } } }
                for m in 0..3 { let a = (fk[m] * zz).arr(); for l in 0..N { if k + l < self.q.len() { out[3 * (k + l) + m] -= a[l]; f[m] += a[l]; } } }
                k += N;
            }
            let (a, b) = (sa.center, sb.center);
            for m in 0..3 { let y = u[m] - 2.0 * mu * p.ab[m] * en; out[3 * a + m] += al * f[m] + y; out[3 * b + m] += be * f[m] - y; }
        }
    } }
}
