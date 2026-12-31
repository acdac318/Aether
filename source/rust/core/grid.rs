// Closed-shell exchange-correlation: Treutler/Lebedev/Becke grids, LDA and GGA functionals, potentials and gradients.
include!("leb.rs");
#[derive(Clone, Copy)] struct Du(f64, f64, f64); // value, d/drho, d/dsigma
impl core::ops::Add for Du { type Output = Du; #[inline(always)] fn add(self, o: Du) -> Du { Du(self.0 + o.0, self.1 + o.1, self.2 + o.2) } }
impl core::ops::Sub for Du { type Output = Du; #[inline(always)] fn sub(self, o: Du) -> Du { Du(self.0 - o.0, self.1 - o.1, self.2 - o.2) } }
impl core::ops::Mul for Du { type Output = Du; #[inline(always)] fn mul(self, o: Du) -> Du { Du(self.0 * o.0, self.1 * o.0 + self.0 * o.1, self.2 * o.0 + self.0 * o.2) } }
impl core::ops::Div for Du { type Output = Du; #[inline(always)] fn div(self, o: Du) -> Du { let q = self.0 / o.0; Du(q, (self.1 - q * o.1) / o.0, (self.2 - q * o.2) / o.0) } }
impl core::ops::Add<f64> for Du { type Output = Du; #[inline(always)] fn add(self, o: f64) -> Du { Du(self.0 + o, self.1, self.2) } }
impl core::ops::Mul<f64> for Du { type Output = Du; #[inline(always)] fn mul(self, o: f64) -> Du { Du(self.0 * o, self.1 * o, self.2 * o) } }
impl Du {
    #[inline(always)] fn f(self, v: f64, d: f64) -> Du { Du(v, d * self.1, d * self.2) }
    fn sqrt(self) -> Du { let r = self.0.sqrt(); self.f(r, 0.5 / r) }
    fn exp(self) -> Du { let r = self.0.exp(); self.f(r, r) }
    fn ln(self) -> Du { self.f(self.0.ln(), 1.0 / self.0) }
    fn atan(self) -> Du { self.f(self.0.atan(), 1.0 / (1.0 + self.0 * self.0)) }
    fn asinh(self) -> Du { self.f(self.0.asinh(), 1.0 / (1.0 + self.0 * self.0).sqrt()) }
    fn inv(self) -> Du { Du(1.0, 0.0, 0.0) / self }
}
// weights: exact exchange, Slater, VWN5, VWN-RPA, B88, LYP, PBE exchange, PBE correlation
pub type Mix = [f64; 8];
fn functional(w: &Mix, rho: f64, sigma: f64) -> (f64, f64, f64) {
    use core::f64::consts::PI;
    let r = Du(rho, 1.0, 0.0);
    let s = Du(sigma.max(1e-40), 0.0, 1.0);
    let c = rho.cbrt();
    let r13 = r.f(c, c / (3.0 * rho));
    let mut e = Du(0.0, 0.0, 0.0);
    let cx = -0.75 * (3.0 / PI).cbrt();
    if w[1] != 0.0 { e = e + r * r13 * (cx * w[1]); }
    let rs = r13.inv() * (0.75 / PI).cbrt();
    let mut vwn = |f: f64, b: f64, c: f64, x0: f64| { if f != 0.0 {
        let x = rs.sqrt();
        let (a, q) = (0.0310907, (4.0 * c - b * b).sqrt());
        let y = x * x + x * b + c;
        let t = ((x * 2.0 + b).inv() * q).atan();
        let d = x + (-x0);
        let v = (x * x / y).ln() + t * (2.0 * b / q) + ((d * d / y).ln() + t * (2.0 * (b + 2.0 * x0) / q)) * (-b * x0 / (x0 * x0 + b * x0 + c));
        e = e + r * v * (a * f);
    } };
    vwn(w[2], 3.72744, 12.9352, -0.10498);
    vwn(w[3], 13.0720, 42.7198, -0.409286);
    if w[4] != 0.0 {
        let h = r * 0.5; let h43 = h * r13 * 0.5f64.cbrt();
        let x = s.sqrt() * 0.5 / h43;
        let b = 0.0042;
        e = e + (h43 * (-1.5 * (0.75 / PI).cbrt()) - h43 * x * x * b / (x * x.asinh() * (6.0 * b) + 1.0)) * (2.0 * w[4]);
    }
    if w[5] != 0.0 {
        let (a, b, c, d) = (0.04918, 0.132, 0.2533, 0.349);
        let i3 = r13.inv();
        let den = (i3 * d + 1.0).inv();
        let del = i3 * c + i3 * d * den;
        let r2 = r * r;
        let om = (i3 * (-c)).exp() * den * i3 * i3 / (r2 * r); // exp(-c/r^1/3)/(1+d/r^1/3) r^-11/3
        let cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let r83 = r2 * r13 * r13;
        // rho_a = rho_b = rho/2, |grad rho_a|^2 = sigma/4
        let g = r2 * 0.25 * (r83 * (4.0 * cf) + s * (del * (-7.0 / 18.0) + 47.0 / 18.0) - s * 0.5 * (del * (-1.0 / 18.0) + 2.5) - s * 0.25 * (del + (-11.0)) * (1.0 / 9.0))
            - r2 * s * (2.0 / 3.0) + r2 * s * ((2.0 / 3.0 - 0.25) * 0.5);
        e = e + (r * den * (-a) - om * g * (a * b)) * w[5];
    }
    let kf = r13 * (3.0 * PI * PI).cbrt();
    if w[6] != 0.0 {
        let (k, mu) = (0.804, 0.2195149727645171);
        let s2 = s / (kf * kf * r * r * 4.0);
        e = e + r * r13 * (cx * w[6]) * ((s2 * (mu / k) + 1.0).inv() * (-k) + (1.0 + k));
    }
    if w[7] != 0.0 {
        let q = rs.sqrt();
        let a = 0.0310907;
        let p = (q * 7.5957 + rs * 3.5876 + rs * q * 1.6382 + rs * rs * 0.49294) * (2.0 * a);
        let ec = (rs * 0.21370 + 1.0) * (p.inv() + 1.0).ln() * (-2.0 * a);
        let (ga, be) = (0.031090690869654895, 0.06672455060314922);
        let t2 = s * PI / (kf * r * r * 16.0);
        let aa = ((ec * (-1.0 / ga)).exp() + (-1.0)).inv() * (be / ga);
        let at = aa * t2;
        let h = (t2 * (be / ga) * (at + 1.0) / (at + at * at + 1.0) + 1.0).ln() * ga;
        e = e + r * (ec + h) * w[7];
    }
    (e.0, e.1, e.2)
}

const BLK: usize = 64;
const AO_CUT: f64 = 1e-8;
pub struct Grid { p: [Vec<f64>; 3], w: Vec<f64>, q: Vec<f64>, blocks: Vec<(usize, usize, usize)> }
fn angular(z: usize, level: usize, r: f64) -> usize {
    let per = if z <= 2 { 0 } else if z <= 10 { 1 } else if z <= 18 { 2 } else { 3 };
    let top = [[50, 86, 110, 110], [110, 194, 194, 194], [194, 302, 302, 302], [302, 302, 434, 434], [434, 590, 590, 590]][level][per];
    let al = [[0.25, 0.5, 1.0, 4.5], [0.1667, 0.5, 0.9, 3.5], [0.1, 0.4, 0.8, 2.5]][per.min(2)];
    let k = al.iter().filter(|&&a| r / (BRAGG[z] + 1e-200) > a).count();
    match top { 50 => [50, 74, 74, 74, 50][k], 86 => [50, 86, 74, 86, 74][k], 110 => [50, 86, 86, 110, 86][k], 194 => [50, 86, 170, 194, 170][k],
        302 => [50, 86, 266, 302, 266][k], 434 => [50, 86, 350, 434, 350][k], _ => [50, 86, 434, 590, 434][k] }
}
impl Grid {
    // Same points and weights as pyscf.dft.Grids(level) for H to Kr
    pub fn new(zs: &[usize], xyz: &[[f64; 3]], level: usize, threads: usize) -> Grid {
        let rad = [[10, 15, 20, 30], [30, 40, 50, 60], [40, 60, 65, 75], [50, 75, 80, 90], [60, 90, 95, 105]];
        let mut g = Grid { p: [Vec::new(), Vec::new(), Vec::new()], w: Vec::new(), q: Vec::new(), blocks: Vec::new() };
        for (a, &z) in zs.iter().enumerate() {
            let nr = rad[level][if z <= 2 { 0 } else if z <= 10 { 1 } else if z <= 18 { 2 } else { 3 }];
            let mut pts: Vec<(usize, usize, [f64; 4])> = Vec::new();
            let step = core::f64::consts::PI / (nr + 1) as f64;
            let ln = XI[z] / 2f64.ln();
            for i in 0..nr {
                let t = (i + 1) as f64 * step;
                let x = t.cos();
                let r = -ln * (1.0 + x).powf(0.6) * ((1.0 - x) / 2.0).ln();
                let dr = step * t.sin() * ln * (1.0 + x).powf(0.6) * (-0.6 / (1.0 + x) * ((1.0 - x) / 2.0).ln() + 1.0 / (1.0 - x));
                let vol = 4.0 * core::f64::consts::PI * r * r * dr;
                for o in lebedev(angular(z, level, r)) {
                    let c = [o[0], o[1], o[2]];
                    let mut seen: Vec<[f64; 3]> = Vec::new();
                    for pm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] { for sg in 0..8usize {
                        let v = [0, 1, 2].map(|k| { let y = c[pm[k]]; if y == 0.0 { 0.0 } else if sg >> k & 1 == 1 { -y } else { y } });
                        if seen.iter().any(|s| (s[0] - v[0]).abs() + (s[1] - v[1]).abs() + (s[2] - v[2]).abs() < 1e-9) { continue; }
                        seen.push(v);
                        let oct = (v[0] < 0.0) as usize * 4 + (v[1] < 0.0) as usize * 2 + (v[2] < 0.0) as usize;
                        pts.push((oct, i, [r * v[0], r * v[1], r * v[2], vol * o[3]]));
                    } }
                }
            }
            pts.sort_by_key(|p| (p.0, p.1)); // compact blocks: one octant, neighbouring radii
            for ch in pts.chunks(BLK) {
                let start = g.q.len();
                let n = (ch.len() + 4 * N - 1) / (4 * N) * (4 * N);
                for k in 0..n { let (_, _, v) = ch[k.min(ch.len() - 1)]; for x in 0..3 { g.p[x].push(v[x] + xyz[a][x]); } g.q.push(if k < ch.len() { v[3] } else { 0.0 }); }
                g.blocks.push((start, n, a));
            }
        }
        g.w = vec![0.0; g.q.len()];
        let to = Shared(g.w.as_mut_ptr());
        let b = Becke::new(zs, xyz);
        share(threads, g.blocks.len(), || (vec![0.0; zs.len()], vec![0.0; zs.len()]), |(p, dist), i| { let to = &to; let (s, n, a) = g.blocks[i];
            for k in s..s + n { if g.q[k] != 0.0 { let t = b.cells(&[g.p[0][k], g.p[1][k], g.p[2][k]], p, dist, None); unsafe { *to.0.add(k) = g.q[k] * p[a] / t; } } } });
        g
    }
}
struct Becke { n: usize, x: Vec<[f64; 3]>, inv: Vec<f64>, a: Vec<f64> }
impl Becke {
    fn new(z: &[usize], x: &[[f64; 3]]) -> Becke {
        let n = z.len();
        let (mut inv, mut a) = (vec![0.0; n * n], vec![0.0; n * n]);
        for i in 0..n { for j in 0..n { if i != j {
            inv[i * n + j] = 1.0 / ((x[i][0] - x[j][0]).powi(2) + (x[i][1] - x[j][1]).powi(2) + (x[i][2] - x[j][2]).powi(2)).sqrt();
            let q = (BRAGG[z[i]] / BRAGG[z[j]]).sqrt();
            a[i * n + j] = (0.25 * (1.0 / q - q)).max(-0.5).min(0.5);
        } } }
        Becke { n, x: x.to_vec(), inv, a }
    }
    // cell functions and distances; optionally d ln s(i,j) / d mu(i,j) for every ordered pair
    fn cells(&self, r: &[f64; 3], p: &mut [f64], dist: &mut [f64], mut d: Option<&mut [f64]>) -> f64 {
        let n = self.n;
        for i in 0..n { dist[i] = ((r[0] - self.x[i][0]).powi(2) + (r[1] - self.x[i][1]).powi(2) + (r[2] - self.x[i][2]).powi(2)).sqrt(); p[i] = 1.0; }
        for i in 1..n { for j in 0..i {
            let mu = (dist[i] - dist[j]) * self.inv[i * n + j];
            let a = self.a[i * n + j];
            let v = mu + a * (1.0 - mu * mu);
            let f = |x: f64| (1.5 - 0.5 * x * x) * x;
            let f1 = f(v);
            let f2 = f(f1);
            let f3 = f(f2);
            let (si, sj) = (0.5 * (1.0 - f3), 0.5 * (1.0 + f3));
            p[i] *= si; p[j] *= sj;
            if let Some(g) = &mut d {
                let df = 0.5 * 3.375 * (1.0 - f2 * f2) * (1.0 - f1 * f1) * (1.0 - v * v) * (1.0 - 2.0 * a * mu);
                g[i * n + j] = if si > 1e-200 { -df / si } else { 0.0 }; // d ln s_i / d mu_ij
                g[j * n + i] = if sj > 1e-200 { -df / sj } else { 0.0 }; // d ln s_j / d mu_ji
            }
        } }
        p.iter().sum()
    }
    // sum over points of e dw/dR for one block whose points move with atom a
    fn response(&self, r: &[f64; 3], a: usize, we: f64, p: &mut [f64], g: &mut [f64], dist: &mut [f64], out: &mut [f64]) {
        let n = self.n;
        let t = self.cells(r, p, dist, Some(&mut *g));
        let mut sum = [0.0; 3];
        for c in 0..n { if c == a { continue; }
            let mut dl = [0.0; 3]; // grad_C of ln P_a - sum_B P_B ln P_B / S
            let u = [0, 1, 2].map(|k| (self.x[c][k] - r[k]) / dist[c].max(1e-12)); // d|r - R_C| / dR_C
            for b in 0..n { if b == c { continue; }
                let iv = self.inv[c * n + b];
                let mu = (dist[c] - dist[b]) * iv;
                // factor of P_C carries mu(c,b), factor of P_B carries mu(b,c) = -mu(c,b)
                let f = -p[c] / t * g[c * n + b] - ((b == a) as usize as f64 - p[b] / t) * g[b * n + c];
                if f == 0.0 { continue; }
                for k in 0..3 { dl[k] += f * (u[k] * iv - mu * (self.x[c][k] - self.x[b][k]) * iv * iv); }
            }
            for k in 0..3 { let v = we * dl[k]; out[3 * c + k] += v; sum[k] += v; }
        }
        for k in 0..3 { out[3 * a + k] -= sum[k]; }
    }
}

struct Ao { list: Vec<(usize, usize)>, v: Vec<f64> } // (AO, centre) and v[component][function][point]
impl Ctx {
    unsafe fn ao_block(&self, g: &Grid, s: usize, n: usize, comps: usize, o: &mut Ao) {
        let mut c = [0.0; 3];
        for x in 0..3 { for k in s..s + n { c[x] += g.p[x][k]; } c[x] /= n as f64; }
        let mut rad = 0.0f64;
        for k in s..s + n { rad = rad.max((0..3).map(|x| (g.p[x][k] - c[x]).powi(2)).sum::<f64>()); }
        let rad = rad.sqrt();
        o.list.clear();
        let mut use_ = Vec::new();
        for (i, sh) in self.shells.iter().enumerate() {
            let r = self.xyz[sh.center];
            let d = ((0..3).map(|x| (r[x] - c[x]).powi(2)).sum::<f64>().sqrt() - rad).max(0.0);
            let mut m = 0.0;
            for f in &sh.f { let mut v = 0.0; for (k, a) in sh.e.iter().enumerate() { let l = f.l as f64; let q = d.max((l / (2.0 * a)).sqrt()); v += f.c[k].abs() * q.powi(f.l as i32) * (-a * q * q).exp(); } if v > m { m = v; } }
            if m > AO_CUT { use_.push((i, o.list.len())); for f in &sh.f { o.list.push((f.ao, sh.center)); } }
        }
        let nf = o.list.len();
        if o.v.len() < comps * nf * n { o.v.resize(comps * nf * n, 0.0); }
        let out = o.v.as_mut_ptr();
        let mut ex = [V::zero(); 32];
        for &(i, at) in &use_ {
            let sh = &self.shells[i];
            let r = self.xyz[sh.center];
            let np = sh.e.len();
            let mut k = 0;
            while k < n {
                let x = [0, 1, 2].map(|t| V::load(g.p[t].as_ptr().add(s + k)) - V::splat(r[t]));
                let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                for (q, a) in sh.e.iter().enumerate() { ex[q] = vexp(r2.scale(-a)); }
                let mut pw = [[V::splat(1.0); 4]; 3];
                for t in 0..3 { for l in 1..4 { pw[t][l] = pw[t][l - 1] * x[t]; } }
                let mut last: *const f64 = core::ptr::null();
                let (mut r0, mut r1, mut r3) = (V::zero(), V::zero(), V::zero());
                for (j, f) in sh.f.iter().enumerate() {
                    if last.is_null() || f.c != *core::slice::from_raw_parts(last, np) {
                        last = f.c.as_ptr();
                        r0 = V::zero(); r1 = V::zero(); r3 = V::zero();
                        for q in 0..np { let y = ex[q].scale(f.c[q]); let a = -2.0 * sh.e[q]; r0 += y; if comps > 1 { r1 = r1.fma(y, V::splat(a)); if comps > 4 { r3 = r3.fma(y, V::splat(a * a)); } } }
                    }
                    let to = |c: usize| out.add((c * nf + at + j) * n + k);
                    if f.l < 2 {
                        let c = f.t[0].1;
                        if f.l == 0 {
                            r0.scale(c).store(to(0));
                            if comps > 1 { let q = r1.scale(c); for t in 0..3 { (x[t] * q).store(to(1 + t)); }
                                if comps > 4 { let z = r3.scale(c); for t in 0..3 { for u in t..3 { let mut h = x[t] * x[u] * z; if t == u { h += q; } h.store(to(4 + SYM[t][u])); } } } }
                        } else {
                            let xm = x[f.m].scale(c);
                            (xm * r0).store(to(0));
                            if comps > 1 { let q = xm * r1; for t in 0..3 { let mut h = x[t] * q; if t == f.m { h += r0.scale(c); } h.store(to(1 + t)); }
                                if comps > 4 { let z = xm * r3; let y = r1.scale(c); for t in 0..3 { for u in t..3 { let mut h = x[t] * x[u] * z; if t == u { h += q; } if t == f.m { h += x[u] * y; } if u == f.m { h += x[t] * y; } h.store(to(4 + SYM[t][u])); } } } }
                        }
                        continue;
                    }
                    let mono = |e: [usize; 3]| pw[0][e[0]] * pw[1][e[1]] * pw[2][e[2]];
                    let (mut p, mut dp, mut hp) = (V::zero(), [V::zero(); 3], [V::zero(); 6]);
                    for (e, c) in &f.t {
                        let e = [e[0] as usize, e[1] as usize, e[2] as usize];
                        p += mono(e).scale(*c);
                        if comps > 1 { for t in 0..3 { if e[t] > 0 { let mut d = e; d[t] -= 1; dp[t] += mono(d).scale(c * e[t] as f64);
                            if comps > 4 { for u in t..3 { if d[u] > 0 { let mut h = d; h[u] -= 1; hp[SYM[t][u]] += mono(h).scale(c * e[t] as f64 * d[u] as f64); } } } } } }
                    }
                    (p * r0).store(to(0));
                    if comps > 1 { let pr = p * r1; for t in 0..3 { (dp[t] * r0 + x[t] * pr).store(to(1 + t)); }
                        if comps > 4 { for t in 0..3 { for u in t..3 { let mut h = hp[SYM[t][u]] * r0 + (dp[t] * x[u] + dp[u] * x[t]) * r1 + x[t] * x[u] * p * r3; if t == u { h += pr; } h.store(to(4 + SYM[t][u])); } } } }
                }
                k += N;
            }
        }
    }
}
const SYM: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
// c[m, n] = a[m, k] b[k, n], n a multiple of 4 lanes
unsafe fn gemm(a: *const f64, m: usize, k: usize, b: *const f64, n: usize, c: *mut f64) {
    let mut p = 0;
    while p < n {
        let mut i = 0;
        while i < m {
            let two = i + 1 < m;
            let mut x = [V::zero(); 8];
            let (r0, r1) = (a.add(i * k), a.add((if two { i + 1 } else { i }) * k));
            for l in 0..k {
                let q = b.add(l * n + p);
                let v = [V::load(q), V::load(q.add(N)), V::load(q.add(2 * N)), V::load(q.add(3 * N))];
                let (s, t) = (V::splat(*r0.add(l)), V::splat(*r1.add(l)));
                for h in 0..4 { x[h] = x[h].fma(s, v[h]); x[4 + h] = x[4 + h].fma(t, v[h]); }
            }
            for h in 0..4 { x[h].store(c.add(i * n + p + h * N)); if two { x[4 + h].store(c.add((i + 1) * n + p + h * N)); } }
            i += 2;
        }
        p += 4 * N;
    }
}
// m[i, j] += sum_p a[i, p] b[j, p]
unsafe fn outer(a: *const f64, b: *const f64, m: usize, n: usize, o: *mut f64) {
    for i in 0..m {
        let r = a.add(i * n);
        let mut j = 0;
        while j < m {
            let w = (m - j).min(4);
            let mut x = [V::zero(); 8];
            let q = [0, 1, 2, 3].map(|h| b.add((j + if h < w { h } else { 0 }) * n));
            let mut p = 0;
            while p < n { let (u, v) = (V::load(r.add(p)), V::load(r.add(p + N))); for h in 0..4 { x[h] = x[h].fma(u, V::load(q[h].add(p))); x[4 + h] = x[4 + h].fma(v, V::load(q[h].add(p + N))); } p += 2 * N; }
            for h in 0..w { *o.add(i * m + j + h) += (x[h] + x[4 + h]).sum(); }
            j += 4;
        }
    }
}
pub enum Rho<'a> { Matrix(&'a [f64]), Orbitals(&'a [f64], usize) } // density, or occupied rows with occupation two
struct Work { prev: Vec<(usize, usize)>, ao: Ao, x: Vec<f64>, psi: Vec<f64>, c: Vec<f64>, z: Vec<f64>, m: Vec<f64>, out: Vec<f64>, e: f64, n: f64 }
impl Work { fn new(size: usize) -> Work { Work { prev: Vec::new(), ao: Ao { list: Vec::new(), v: Vec::new() }, x: Vec::new(), psi: Vec::new(), c: Vec::new(), z: Vec::new(), m: Vec::new(), out: vec![0.0; size], e: 0.0, n: 0.0 } } }
impl Work { fn flush(&mut self, n: usize) { let nf = self.prev.len(); for (i, a) in self.prev.iter().enumerate() { for (j, b) in self.prev.iter().enumerate() { self.out[a.0 * n + b.0] += self.m[i * nf + j] + self.m[j * nf + i]; } } self.prev.clear(); } }
fn fit(v: &mut Vec<f64>, n: usize) { if v.len() < n { v.resize(n, 0.0); } }
// x[nf, pts] = D y
unsafe fn apply(rho: &Rho, n: usize, list: &[(usize, usize)], y: *const f64, np: usize, c: &mut Vec<f64>, psi: &mut Vec<f64>, x: *mut f64, have: bool) {
    let nf = list.len();
    match rho {
        Rho::Matrix(d) => { if !have { fit(c, nf * nf); for (i, a) in list.iter().enumerate() { for (j, b) in list.iter().enumerate() { c[i * nf + j] = d[a.0 * n + b.0]; } } } gemm(c.as_ptr(), nf, nf, y, np, x); }
        Rho::Orbitals(o, occ) => {
            if !have { fit(c, 2 * occ * nf); for m in 0..*occ { for (j, b) in list.iter().enumerate() { let v = o[m * n + b.0]; c[m * nf + j] = v; c[occ * nf + j * occ + m] = 2.0 * v; } } }
            fit(psi, occ * np);
            gemm(c.as_ptr(), *occ, nf, y, np, psi.as_mut_ptr());
            gemm(c.as_ptr().add(occ * nf), nf, *occ, psi.as_ptr(), np, x);
        }
    }
}
impl Ctx {
    // Returns E_xc and the electron count; adds the potential matrix to v.
    pub fn vxc(&self, g: &Grid, mix: &Mix, rho: &Rho, v: &mut [f64]) -> (f64, f64) {
        let n = self.nao;
        let gga = mix[4..].iter().any(|x| *x != 0.0);
        let parts = share(self.threads, g.blocks.len(), || Work::new(n * n), |w, b| unsafe {
            let (s, np, _) = g.blocks[b];
            self.ao_block(g, s, np, if gga { 4 } else { 1 }, &mut w.ao);
            let nf = w.ao.list.len();
            if nf == 0 { return; }
            fit(&mut w.x, nf * np); fit(&mut w.z, nf * np);
            if w.prev != w.ao.list { w.flush(n); w.prev.clone_from(&w.ao.list); w.m.clear(); w.m.resize(nf * nf, 0.0); } // neighbouring blocks share a function list
            let phi = w.ao.v.as_ptr();
            apply(rho, n, &w.ao.list, phi, np, &mut w.c, &mut w.psi, w.x.as_mut_ptr(), false);
            let (mut r, mut d) = ([0.0; BLK + 32], [[0.0; BLK + 32]; 3]);
            density_at(phi, w.x.as_ptr(), nf, np, gga, &mut r, &mut d);
            let (mut f0, mut fs) = ([0.0; BLK + 32], [[0.0; BLK + 32]; 3]);
            for k in 0..np { let q = g.w[s + k]; if r[k] < 1e-12 || q == 0.0 { continue; }
                let sg = d[0][k] * d[0][k] + d[1][k] * d[1][k] + d[2][k] * d[2][k];
                let (e, vr, vs) = functional(mix, r[k], sg);
                w.e += q * e; w.n += q * r[k];
                f0[k] = 0.5 * q * vr; for t in 0..3 { fs[t][k] = 2.0 * q * vs * d[t][k]; }
            }
            combine(phi, nf, np, gga, &f0, &fs, w.z.as_mut_ptr());
            outer(w.z.as_ptr(), phi, nf, np, w.m.as_mut_ptr());
        });
        let (mut e, mut ne) = (0.0, 0.0);
        for mut p in parts { p.flush(n); e += p.e; ne += p.n; for k in 0..n * n { v[k] += p.out[k]; } }
        (e, ne)
    }
    // Exact derivative of the quadrature energy, including moving grid points and Becke weights.
    pub fn xc_grad(&self, g: &Grid, mix: &Mix, rho: &Rho, zs: &[usize], out: &mut [f64]) {
        let n = self.nao;
        let na = zs.len();
        let gga = mix[4..].iter().any(|x| *x != 0.0);
        let becke = Becke::new(zs, &self.xyz[..na]);
        let parts = share(self.threads, g.blocks.len(), || (Work::new(out.len()), vec![0.0; na], vec![0.0; na * na], vec![0.0; na], vec![0.0; 3 * na]), |(w, p, dl, dist, loc), b| unsafe {
            let (s, np, parent) = g.blocks[b];
            self.ao_block(g, s, np, if gga { 10 } else { 4 }, &mut w.ao);
            let nf = w.ao.list.len();
            if nf == 0 { return; }
            fit(&mut w.x, 2 * nf * np); fit(&mut w.z, nf * np);
            let phi = w.ao.v.as_ptr();
            apply(rho, n, &w.ao.list, phi, np, &mut w.c, &mut w.psi, w.x.as_mut_ptr(), false);
            let (mut r, mut d) = ([0.0; BLK + 32], [[0.0; BLK + 32]; 3]);
            density_at(phi, w.x.as_ptr(), nf, np, gga, &mut r, &mut d);
            let (mut f0, mut fs) = ([0.0; BLK + 32], [[0.0; BLK + 32]; 3]);
            for k in 0..np { let q = g.w[s + k]; if r[k] < 1e-12 || q == 0.0 { continue; }
                let sg = d[0][k] * d[0][k] + d[1][k] * d[1][k] + d[2][k] * d[2][k];
                let (e, vr, vs) = functional(mix, r[k], sg);
                f0[k] = q * vr; for t in 0..3 { fs[t][k] = 2.0 * q * vs * d[t][k]; }
                if na > 1 && (q * e).abs() > 1e-14 { becke.response(&[g.p[0][s + k], g.p[1][s + k], g.p[2][s + k]], parent, q * e, p, dl, dist, &mut w.out); }
            }
            combine(phi, nf, np, gga, &f0, &fs, w.z.as_mut_ptr());
            let y = w.x.as_mut_ptr().add(nf * np);
            apply(rho, n, &w.ao.list, w.z.as_ptr(), np, &mut w.c, &mut w.psi, y, true);
            for x in loc.iter_mut() { *x = 0.0; }
            for (i, a) in w.ao.list.iter().enumerate() { for x in 0..3 {
                let mut v = dot(phi.add(((1 + x) * nf + i) * np), y.add(i * np), np);
                if gga { let xi = w.x.as_ptr().add(i * np); for t in 0..3 { let h = phi.add(((4 + SYM[x][t]) * nf + i) * np); let mut z = V::zero(); let mut k = 0; while k < np { z = z.fma(V::load(h.add(k)) * V::load(fs[t].as_ptr().add(k)), V::load(xi.add(k))); k += N; } v += z.sum(); } }
                loc[3 * a.1 + x] -= 2.0 * v;
            } }
            for a in 0..na { if a != parent { for x in 0..3 { w.out[3 * a + x] += loc[3 * a + x]; w.out[3 * parent + x] -= loc[3 * a + x]; } } }
        });
        for p in &parts { for k in 0..out.len() { out[k] += p.0.out[k]; } }
    }
}
unsafe fn density_at(phi: *const f64, x: *const f64, nf: usize, np: usize, gga: bool, r: &mut [f64], d: &mut [[f64; BLK + 32]; 3]) {
    let mut k = 0;
    while k < np {
        let mut a = [V::zero(); 4];
        for i in 0..nf { let y = V::load(x.add(i * np + k)); a[0] = a[0].fma(V::load(phi.add(i * np + k)), y); if gga { for t in 0..3 { a[1 + t] = a[1 + t].fma(V::load(phi.add(((1 + t) * nf + i) * np + k)), y); } } }
        a[0].store(r.as_mut_ptr().add(k));
        if gga { for t in 0..3 { a[1 + t].scale(2.0).store(d[t].as_mut_ptr().add(k)); } }
        k += N;
    }
}
unsafe fn combine(phi: *const f64, nf: usize, np: usize, gga: bool, f0: &[f64], fs: &[[f64; BLK + 32]; 3], z: *mut f64) {
    for i in 0..nf { let mut k = 0; while k < np {
        let mut a = V::load(f0.as_ptr().add(k)) * V::load(phi.add(i * np + k));
        if gga { for t in 0..3 { a = a.fma(V::load(fs[t].as_ptr().add(k)), V::load(phi.add(((1 + t) * nf + i) * np + k))); } }
        a.store(z.add(i * np + k));
        k += N;
    } }
}
