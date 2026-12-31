// Contracted s and sp shells. McMurchie–Davidson with SIMD over ket primitives,
// an early ket contraction, and adjoint (density-contracted) nuclear gradients.
const TWO_PI_52: f64 = 34.986836655249725; // 2 pi^(5/2)
const TMAX: f64 = 48.0;
const STRIDE: usize = 21; // F_0..F_19 and exp(-T)

pub const NONE: usize = usize::MAX;
// kind 0: one s function, 1: sp or p, 2: anything else (d, f, general contraction)
pub struct Shell { pub center: usize, pub species: usize, pub kind: usize, pub ao: [usize; 4], pub e: Vec<f64>, pub cs: Vec<f64>, pub cp: Vec<f64>, pub f: Vec<Fun> }
impl Shell {
    pub fn lmax(&self) -> usize { self.f.iter().map(|f| f.l).max().unwrap() }
    pub fn new(center: usize, species: usize, e: Vec<f64>, f: Vec<Fun>) -> Shell {
        let n = e.len();
        let mut s = Shell { center, species, kind: 2, ao: [NONE; 4], e, cs: vec![0.0; n], cp: vec![0.0; n], f };
        let ones: Vec<usize> = (0..s.f.len()).filter(|&i| s.f[i].l == 1).collect();
        let zero: Vec<usize> = (0..s.f.len()).filter(|&i| s.f[i].l == 0).collect();
        if s.lmax() > 1 || zero.len() > 1 || !(ones.is_empty() || ones.len() == 3 && (1..3).all(|k| s.f[ones[k]].c == s.f[ones[0]].c)) { return s; }
        s.kind = !ones.is_empty() as usize;
        for &i in &zero { s.ao[0] = s.f[i].ao; for k in 0..n { s.cs[k] = s.f[i].c[k] * s.f[i].t[0].1; } }
        for &i in &ones { s.ao[1 + s.f[i].m] = s.f[i].ao; for k in 0..n { s.cp[k] = s.f[i].c[k] * s.f[i].t[0].1; } }
        s
    }
}
pub struct Pair {
    pub a: usize, pub b: usize, pub kind: usize, pub n: usize, pub np: usize, pub same: bool,
    pub ab: [f64; 3], pub bound: f64, d: Vec<f64>, pub g: Option<Gen>,
}
// fields of the structure-of-arrays block, each padded to a multiple of N
const FP: usize = 0; const FX: usize = 1; const FA: usize = 4; const FB: usize = 7; const FV: usize = 10;
const FW: usize = 11; const FAL: usize = 15; const FBE: usize = 16; const FQ: usize = 17; const FI: usize = 18; const FK: usize = 19; const NF: usize = 20;

pub fn boys_table() -> &'static [f64] {
    static T: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    T.get_or_init(make_table)
}
fn make_table() -> Vec<f64> {
    let rows = 48 * 32 + 1;
    let mut t = vec![0.0; rows * STRIDE];
    for i in 0..rows {
        let x = i as f64 / 32.0;
        let e = (-x).exp();
        let mut f = 0.0;
        let mut m = 160usize;
        loop {
            f = (2.0 * x * f + e) / (2 * m + 1) as f64;
            if m < STRIDE - 1 { t[i * STRIDE + m] = f; }
            if m == 0 { break; }
            m -= 1;
        }
        t[i * STRIDE + STRIDE - 1] = e;
    }
    t
}

// F_0..F_{M-1}. Taylor expansion of the highest order, then stable downward recursion.
#[inline(always)]
unsafe fn boys<const M: usize>(tab: *const f64, t: V) -> [V; M] {
    let mut f = [V::zero(); M];
    let ts = t.arr();
    let mut inside = true;
    for l in 0..N { inside &= ts[l] < TMAX; }
    if inside {
        let mut rows = [tab; N];
        let mut ds = [0.0; N];
        for l in 0..N {
            let k = (ts[l] * 32.0 + 0.5) as i32 as usize;
            ds[l] = k as f64 * 0.03125 - ts[l];
            rows[l] = tab.add(k * STRIDE);
        }
        let d = V::new(ds);
        let c = |k: usize| V::gather(&rows, k);
        let taylor = |m: usize| c(m) + d * (c(m + 1) + d.scale(0.5) * (c(m + 2) + d.scale(1.0 / 3.0) * (c(m + 3)
            + d.scale(0.25) * (c(m + 4) + d.scale(0.2) * c(m + 5)))));
        if M <= 2 {
            for m in 0..M { f[m] = taylor(m); }
        } else {
            let one = V::splat(1.0);
            let e = c(STRIDE - 1) * (one + d * (one + d.scale(0.5) * (one + d.scale(1.0 / 3.0) * (one + d.scale(0.25)
                * (one + d.scale(0.2) * (one + d.scale(1.0 / 6.0)))))));
            let t2 = t + t;
            f[M - 1] = taylor(M - 1);
            let mut m = M - 1;
            while m > 0 { m -= 1; f[m] = (t2 * f[m + 1] + e).scale(1.0 / (2 * m + 1) as f64); }
        }
        return f;
    }
    let mut a = [[0.0; N]; M];
    for l in 0..N {
        let x = ts[l];
        if x >= TMAX {
            a[0][l] = 0.5 * (core::f64::consts::PI / x).sqrt();
            for m in 1..M { a[m][l] = a[m - 1][l] * (2 * m - 1) as f64 / (2.0 * x); }
        } else {
            let k = (x * 32.0 + 0.5) as i32 as usize;
            let d = k as f64 * 0.03125 - x;
            let r = tab.add(k * STRIDE);
            for m in 0..M {
                let c = |j: usize| *r.add(m + j);
                a[m][l] = c(0) + d * (c(1) + d / 2.0 * (c(2) + d / 3.0 * (c(3) + d / 4.0 * (c(4) + d / 5.0 * c(5)))));
            }
        }
    }
    for m in 0..M { f[m] = V::new(a[m]); }
    f
}

// One lane group of a shell pair. `s` is +v on the bra and -v on the ket (derivative parity).
#[derive(Clone, Copy)]
struct Dat { pa: [V; 3], pb: [V; 3], v: V, s: V, w: [V; 4], al: V, be: V }
impl Pair {
    #[inline(always)] fn f(&self, k: usize) -> *const f64 { unsafe { self.d.as_ptr().add(k * self.np) } }
    #[inline(always)] unsafe fn dat(&self, i: usize, ket: bool, broadcast: bool) -> Dat {
        let g = |k: usize| if broadcast { V::splat(*self.f(k).add(i)) } else { V::load(self.f(k).add(i)) };
        let v = g(FV);
        Dat { pa: [g(FA), g(FA + 1), g(FA + 2)], pb: [g(FB), g(FB + 1), g(FB + 2)], v,
              s: if ket { V::zero() - v } else { v }, w: [g(FW), g(FW + 1), g(FW + 2), g(FW + 3)], al: g(FAL), be: g(FBE) }
    }
}
const D2: [[usize; 3]; 3] = [[4, 5, 6], [5, 7, 8], [6, 8, 9]];

// Hermite <-> AO pair maps. expand: integrals. fold: adjoint. split: adjoint of d/d(A-B) at fixed P,
// without the Gaussian prefactor, which only rescales the energy of the primitive.
struct Ss; struct Ls; struct Ll;
impl Ss {
    #[inline(always)] fn expand(g: &[V; 1], d: &Dat, o: &mut [V; 1]) { o[0] += d.w[0] * g[0]; }
    #[inline(always)] fn fold(c: &[V; 1], d: &Dat) -> [V; 1] { [d.w[0] * c[0]] }
    #[inline(always)] fn split(_c: &[V; 1], _d: &Dat) -> [[V; 1]; 3] { [[V::zero()]; 3] }
}
impl Ls {
    #[inline(always)] fn expand(g: &[V; 4], d: &Dat, o: &mut [V; 4]) {
        o[0] += d.w[0] * g[0];
        for i in 0..3 { o[i + 1] += d.w[1] * (d.pa[i] * g[0] + d.s * g[i + 1]); }
    }
    #[inline(always)] fn fold(c: &[V; 4], d: &Dat) -> [V; 4] {
        let k = [d.w[1] * c[1], d.w[1] * c[2], d.w[1] * c[3]];
        [d.w[0] * c[0] + d.pa[0] * k[0] + d.pa[1] * k[1] + d.pa[2] * k[2], d.s * k[0], d.s * k[1], d.s * k[2]]
    }
    #[inline(always)] fn split(c: &[V; 4], d: &Dat) -> [[V; 1]; 3] {
        let f = V::zero() - d.be * d.w[1];
        [[f * c[1]], [f * c[2]], [f * c[3]]]
    }
}
impl Ll {
    #[inline(always)] fn expand(g: &[V; 10], d: &Dat, o: &mut [V; 16]) {
        o[0] += d.w[0] * g[0];
        let vd = d.v * g[0];
        for i in 0..3 {
            let a = d.pa[i] * g[0] + d.s * g[i + 1];
            o[4 * i + 4] += d.w[1] * a;
            o[i + 1] += d.w[2] * (d.pb[i] * g[0] + d.s * g[i + 1]);
            for j in 0..3 {
                let mut t = d.pb[j] * a + d.s * (d.pa[i] * g[j + 1] + d.s * g[D2[i][j]]);
                if i == j { t += vd; }
                o[4 * i + 5 + j] += d.w[3] * t;
            }
        }
    }
    #[inline(always)] fn parts(c: &[V; 16], d: &Dat) -> ([V; 3], [V; 3]) {
        let mut a = [V::zero(); 3];
        let mut b = [V::zero(); 3];
        for k in 0..3 {
            a[k] = d.w[1] * c[4 * k + 4] + d.w[3] * (d.pb[0] * c[4 * k + 5] + d.pb[1] * c[4 * k + 6] + d.pb[2] * c[4 * k + 7]);
            b[k] = d.w[2] * c[k + 1] + d.w[3] * (d.pa[0] * c[5 + k] + d.pa[1] * c[9 + k] + d.pa[2] * c[13 + k]);
        }
        (a, b)
    }
    #[inline(always)] fn fold(c: &[V; 16], d: &Dat) -> [V; 10] {
        let (a, b) = Self::parts(c, d);
        let mut h = [V::zero(); 10];
        h[0] = d.w[0] * c[0] + d.w[3] * d.v * (c[5] + c[10] + c[15]);
        for k in 0..3 { h[0] += d.pa[k] * a[k] + d.w[2] * d.pb[k] * c[k + 1]; h[k + 1] = d.s * (a[k] + b[k]); }
        let f = d.w[3] * d.v * d.v;
        h[4] = f * c[5]; h[7] = f * c[10]; h[9] = f * c[15];
        h[5] = f * (c[6] + c[9]); h[6] = f * (c[7] + c[13]); h[8] = f * (c[11] + c[14]);
        h
    }
    #[inline(always)] fn split(c: &[V; 16], d: &Dat) -> [[V; 4]; 3] {
        let (a, b) = Self::parts(c, d);
        let f = d.w[3] * d.s;
        let (fa, fb) = (f * d.al, f * d.be);
        let mut o = [[V::zero(); 4]; 3];
        for k in 0..3 {
            o[k][0] = d.al * b[k] - d.be * a[k];
            for l in 0..3 { o[k][l + 1] = fa * c[4 * l + 5 + k] - fb * c[4 * k + 5 + l]; }
        }
        o
    }
}
