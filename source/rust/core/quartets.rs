// Shell pairs, packed two-particle integrals and contracted nuclear gradients for any set of particle species.
// AO pairs exist only within one species. at[i n + j] numbers them, electrons first, so the electronic block of every
// packed quantity has the ordinary eightfold layout.
pub struct Ctx { pub at: Vec<u32>, pub np: usize, pub species: Vec<usize>, pub tab: &'static [f64], pub shells: Vec<Shell>, pub xyz: Vec<[f64; 3]>, pub q: Vec<f64>, pub nao: usize,
                 pub pairs: Vec<Pair>, pub cut: f64, pub prim: f64, pub threads: usize }
#[inline(always)] pub fn tri(i: usize) -> usize { i * (i + 1) / 2 }
#[inline(always)] pub fn idx(i: usize, j: usize) -> usize { if i >= j { tri(i) + j } else { tri(j) + i } }

pub fn make_pair(sh: &[Shell], xyz: &[[f64; 3]], mut a: usize, mut b: usize, generic: bool) -> Pair {
    if sh[a].kind < sh[b].kind { core::mem::swap(&mut a, &mut b); }
    let (sa, sb) = (&sh[a], &sh[b]);
    let (ra, rb) = (xyz[sa.center], xyz[sb.center]);
    let same = sa.center == sb.center;
    let ab = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
    let r2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
    let mut rows: Vec<[f64; NF]> = Vec::new();
    for i in 0..sa.e.len() { for j in 0..sb.e.len() {
        let (ea, eb) = (sa.e[i], sb.e[j]);
        let p = ea + eb;
        let mu = ea * eb / p;
        if mu * r2 > 80.0 { continue; }
        let k = (-mu * r2).exp() / p;
        let mut r = [0.0; NF];
        r[FP] = p;
        let (mut fa, mut fb) = (0.0f64, 0.0f64);
        for x in 0..3 {
            r[FX + x] = if same { ra[x] } else { (ea * ra[x] + eb * rb[x]) / p };
            r[FA + x] = if same { 0.0 } else { -eb / p * ab[x] };
            r[FB + x] = if same { 0.0 } else { ea / p * ab[x] };
            fa = fa.max(r[FA + x].abs());
            fb = fb.max(r[FB + x].abs());
        }
        r[FV] = 0.5 / p;
        r[FW] = k * sa.cs[i] * sb.cs[j];
        r[FW + 1] = k * sa.cp[i] * sb.cs[j];
        r[FW + 2] = k * sa.cs[i] * sb.cp[j];
        r[FW + 3] = k * sa.cp[i] * sb.cp[j];
        r[FAL] = ea / p; r[FBE] = eb / p;
        r[FI] = (i * 64 + j) as f64; r[FK] = k;
        let w = p.sqrt().recip();
        let big = |s: &Shell, i: usize, f: f64| s.f.iter().map(|g| g.c[i].abs() * g.t[0].1.abs() * (1.5 * f.max(w)).powi(g.l as i32)).fold(0.0f64, f64::max);
        r[FQ] = k * big(sa, i, fa) * big(sb, j, fb) * p.powf(-0.25) * 5.0; // sqrt(2 pi^{5/2} / sqrt 2) = 4.97
        rows.push(r);
    } }
    rows.sort_by(|x, y| y[FQ].partial_cmp(&x[FQ]).unwrap());
    let n = rows.len();
    let np = (n + N - 1) / N * N;
    let mut d = vec![0.0; NF * np];
    for k in 0..np { for f in 0..NF {
        // zero-weight padding keeps every lane finite
        d[f * np + k] = if k < n { rows[k][f] } else if f == FP { 1.0 } else if f < FA && n > 0 { rows[n - 1][f] } else { 0.0 };
    } }
    let kind = if sa.kind == 2 { 3 } else { sa.kind + sb.kind };
    let mut p = Pair { a, b, kind, n, np, same, ab, bound: 0.0, d, g: None };
    if generic && n > 0 { p.g = Some(build_gen(sa, sb, &p)); }
    p
}
#[inline(always)] unsafe fn uninit<T>() -> T { #[allow(clippy::uninit_assumed_init)] core::mem::MaybeUninit::uninit().assume_init() }

macro_rules! class {
    ($eri:ident, $grd:ident, $B:ident, $fb:expr, $hb:expr, $lb:expr, $K:ident, $fk:expr, $hk:expr, $lk:expr, $o:expr, $r:ident, $rg:ident, $nr:expr, $gm:expr) => {
        #[inline(never)]
        unsafe fn $eri(c: &Ctx, p: &Pair, q: &Pair, out: &mut [f64; 256]) {
            const FKP: usize = ($fk + N - 1) / N * N;
            let tab = c.tab.as_ptr();
            let mut acc = [[V::zero(); FKP / N]; $fb];
            for i in 0..p.n {
                let bp = *p.f(FQ).add(i);
                if bp * *q.f(FQ) < c.prim { break; }
                let (pp, px, py, pz) = (V::splat(*p.f(FP).add(i)), V::splat(*p.f(FX).add(i)), V::splat(*p.f(FX + 1).add(i)), V::splat(*p.f(FX + 2).add(i)));
                let mut t = [[V::zero(); $fk]; $hb];
                let mut j = 0;
                while j < q.np && bp * *q.f(FQ).add(j) >= c.prim {
                    let qp = V::load(q.f(FP).add(j));
                    let inv = V::splat(1.0) / (pp + qp);
                    let rho = pp * qp * inv;
                    let (x, y, z) = (px - V::load(q.f(FX).add(j)), py - V::load(q.f(FX + 1).add(j)), pz - V::load(q.f(FX + 2).add(j)));
                    let mut b = boys::<{ $o + 1 }>(tab, rho * (x * x + y * y + z * z));
                    let mut s = inv.sqrt();
                    let f = rho.scale(-2.0);
                    b[0] = b[0] * s;
                    for m in 1..$o + 1 { s = s * f; b[m] = b[m] * s; }
                    let r = $r(x, y, z, &b);
                    let d = q.dat(j, true, false);
                    for h in 0..$hb {
                        let mut g = [V::zero(); $hk];
                        for k in 0..$hk { g[k] = r[SUM[h][k] as usize]; }
                        $K::expand(&g, &d, &mut t[h]);
                    }
                    j += N;
                }
                let d = p.dat(i, false, true);
                let mut k = 0;
                while k < $fk {
                    let mut g = [V::zero(); $hb];
                    for h in 0..$hb { let mut a = [0.0; N]; for l in 0..N { if k + l < $fk { a[l] = t[h][k + l].sum(); } } g[h] = V::new(a); }
                    let mut o = [V::zero(); $fb];
                    $B::expand(&g, &d, &mut o);
                    for m in 0..$fb { acc[m][k / N] += o[m]; }
                    k += N;
                }
            }
            for m in 0..$fb { for k in 0..FKP / N {
                let a = acc[m][k].scale(TWO_PI_52).arr();
                for l in 0..N { if k * N + l < $fk { out[m * $fk + k * N + l] = a[l]; } }
            } }
        }
        // g[bra function][ket function] is the two-particle density of this shell quartet.
        #[inline(never)]
        unsafe fn $grd(c: &Ctx, p: &Pair, q: &Pair, gam: &[f64; 256], tau: f64, out: &mut [f64; 12]) -> f64 {
            let tab = c.tab.as_ptr();
            let mut fd: [[[V; $hk]; $fb]; $gm / N + 1] = uninit(); // written before it is read
            let mut sp: [[[[V; $lk]; $fb]; 3]; $gm / N + 1] = uninit();
            let mut groups = 0;
            let p0 = *p.f(FQ);
            while groups * N < q.np && p0 * *q.f(FQ).add(groups * N) >= tau {
                let d = q.dat(groups * N, true, false);
                for m in 0..$fb {
                    let mut x = [V::zero(); $fk];
                    for k in 0..$fk { x[k] = V::splat(gam[m * $fk + k]); }
                    fd[groups][m] = $K::fold(&x, &d);
                    if !q.same { let s = $K::split(&x, &d); for w in 0..3 { sp[groups][w][m] = s[w]; } }
                }
                groups += 1;
            }
            let (mut ga, mut gb, mut gc, mut gd) = ([V::zero(); 3], [V::zero(); 3], [V::zero(); 3], [V::zero(); 3]);
            let mut et = V::zero();
            for i in 0..p.n {
                let bp = *p.f(FQ).add(i);
                if bp * *q.f(FQ) < tau { break; }
                let (pp, px, py, pz) = (V::splat(*p.f(FP).add(i)), V::splat(*p.f(FX).add(i)), V::splat(*p.f(FX + 1).add(i)), V::splat(*p.f(FX + 2).add(i)));
                let bd = p.dat(i, false, true);
                let mub = (bd.al * bd.be * pp).scale(-2.0);
                for j in 0..groups {
                    if bp * *q.f(FQ).add(j * N) < tau { break; }
                    let kq = j * N;
                    let qp = V::load(q.f(FP).add(kq));
                    let inv = V::splat(1.0) / (pp + qp);
                    let rho = pp * qp * inv;
                    let (x, y, z) = (px - V::load(q.f(FX).add(kq)), py - V::load(q.f(FX + 1).add(kq)), pz - V::load(q.f(FX + 2).add(kq)));
                    let mut b = boys::<{ $o + 2 }>(tab, rho * (x * x + y * y + z * z));
                    let mut s = inv.sqrt();
                    let f = rho.scale(-2.0);
                    b[0] = b[0] * s;
                    for m in 1..$o + 2 { s = s * f; b[m] = b[m] * s; }
                    let r = $rg(x, y, z, &b);
                    let mut dens = [V::zero(); $nr];
                    let mut u = [V::zero(); 3];
                    let mut w = [V::zero(); 3];
                    for k in 0..$hk {
                        let mut col = [V::zero(); $fb];
                        for m in 0..$fb { col[m] = fd[j][m][k]; }
                        let h = $B::fold(&col, &bd);
                        for m in 0..$hb { dens[SUM[m][k] as usize] += h[m]; }
                        if !p.same {
                            let g = $B::split(&col, &bd);
                            for t in 0..3 { for m in 0..$lb { u[t] += g[t][m] * r[SUM[m][k] as usize]; } }
                        }
                    }
                    if !q.same { for t in 0..3 { for k in 0..$lk {
                        let mut col = [V::zero(); $fb];
                        for m in 0..$fb { col[m] = sp[j][t][m][k]; }
                        let h = $B::fold(&col, &bd);
                        for m in 0..$hb { w[t] += h[m] * r[SUM[m][k] as usize]; }
                    } } }
                    let mut e = V::zero();
                    let mut g = [V::zero(); 3];
                    for m in 0..$nr { e += dens[m] * r[m]; for t in 0..3 { g[t] += dens[m] * r[UP[m][t] as usize]; } }
                    et += e;
                    let (al, be) = (V::load(q.f(FAL).add(kq)), V::load(q.f(FBE).add(kq)));
                    let mk = (al * be * qp).scale(-2.0) * e;
                    let mb = mub * e;
                    for t in 0..3 {
                        let su = u[t] + mb.scale(p.ab[t]);
                        let sw = w[t] + mk.scale(q.ab[t]);
                        ga[t] += bd.al * g[t] + su;
                        gb[t] += bd.be * g[t] - su;
                        gc[t] += sw - al * g[t];
                        gd[t] += V::zero() - sw - be * g[t];
                    }
                }
            }
            for t in 0..3 {
                out[t] = ga[t].sum() * TWO_PI_52; out[3 + t] = gb[t].sum() * TWO_PI_52;
                out[6 + t] = gc[t].sum() * TWO_PI_52; out[9 + t] = gd[t].sum() * TWO_PI_52;
            }
            et.sum() * TWO_PI_52
        }
    };
}
class!(e_ss_ss, g_ss_ss, Ss, 1, 1, 1, Ss, 1, 1, 1, 0, rtuv0, rtuv1, 1, 400);
class!(e_ls_ss, g_ls_ss, Ls, 4, 4, 1, Ss, 1, 1, 1, 1, rtuv1, rtuv2, 4, 400);
class!(e_ls_ls, g_ls_ls, Ls, 4, 4, 1, Ls, 4, 4, 1, 2, rtuv2, rtuv3, 10, 200);
class!(e_ll_ss, g_ll_ss, Ll, 16, 10, 4, Ss, 1, 1, 1, 2, rtuv2, rtuv3, 10, 400);
class!(e_ll_ls, g_ll_ls, Ll, 16, 10, 4, Ls, 4, 4, 1, 3, rtuv3, rtuv4, 20, 200);
class!(e_ll_ll, g_ll_ll, Ll, 16, 10, 4, Ll, 16, 10, 4, 4, rtuv4, rtuv5, 35, 100);
type EriFn = unsafe fn(&Ctx, &Pair, &Pair, &mut [f64; 256]);
type GradFn = unsafe fn(&Ctx, &Pair, &Pair, &[f64; 256], f64, &mut [f64; 12]) -> f64;
fn eri_fn(b: usize, k: usize) -> EriFn { match (b, k) { (0, 0) => e_ss_ss, (1, 0) => e_ls_ss, (1, 1) => e_ls_ls, (2, 0) => e_ll_ss, (2, 1) => e_ll_ls, _ => e_ll_ll } }
fn grad_fn(b: usize, k: usize) -> GradFn { match (b, k) { (0, 0) => g_ss_ss, (1, 0) => g_ls_ss, (1, 1) => g_ls_ls, (2, 0) => g_ll_ss, (2, 1) => g_ll_ls, _ => g_ll_ll } }
const NFUN: [usize; 3] = [1, 4, 16];
const GPRIM: f64 = 0.1;
impl Pair {
    // AO labels of the pair functions in kernel order; functions absent from a p shell are marked NONE
    fn aos(&self, sh: &[Shell]) -> Vec<(usize, usize)> {
        if self.kind == 3 { return self.g.as_ref().unwrap().ao.iter().map(|&(i, j)| (i as usize, j as usize)).collect(); }
        let (a, b) = (&sh[self.a].ao, &sh[self.b].ao);
        match self.kind { 0 => vec![(a[0], b[0])], 1 => (0..4).map(|i| (a[i], b[0])).collect(), _ => (0..16).map(|m| (a[m / 4], b[m % 4])).collect() }
    }
}
struct Shared(*mut f64);
unsafe impl Sync for Shared {}
// Run f(worker state, i) for all i, largest tasks first. Serial on WebAssembly.
fn share<S: Send>(threads: usize, n: usize, new: impl Fn() -> S + Sync, f: impl Fn(&mut S, usize) + Sync) -> Vec<S> {
    #[cfg(not(target_arch = "wasm32"))]
    if threads > 1 {
        let next = std::sync::atomic::AtomicUsize::new(0);
        return std::thread::scope(|s| { let h: Vec<_> = (0..threads).map(|_| s.spawn(|| { let mut w = new();
            loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= n { break; } f(&mut w, i); } w })).collect();
            h.into_iter().map(|x| x.join().unwrap()).collect() });
    }
    let _ = threads;
    let mut w = new();
    for i in 0..n { f(&mut w, i); }
    vec![w]
}

impl Ctx {
    #[inline(always)] pub fn pair(&self, i: usize, j: usize) -> usize { self.at[i * self.nao + j] as usize }
    pub fn new(shells: Vec<Shell>, xyz: Vec<[f64; 3]>, q: Vec<f64>, nao: usize, cut: f64, prim: f64, threads: usize) -> Ctx {
        let mut species = vec![0; nao];
        for s in &shells { for f in &s.f { species[f.ao] = s.species; } }
        let (mut at, mut np) = (vec![u32::MAX; nao * nao], 0);
        for i in 0..nao { for j in 0..=i { if species[i] == species[j] { at[i * nao + j] = np as u32; at[j * nao + i] = np as u32; np += 1; } } }
        let mut c = Ctx { at, np, species, tab: boys_table(), shells, xyz, q, nao, pairs: Vec::new(), cut, prim, threads };
        c.pairs();
        c
    }
    pub fn pairs(&mut self) {
        let generic = self.shells.iter().any(|s| s.kind == 2);
        let mut v: Vec<Pair> = Vec::new();
        for a in 0..self.shells.len() { for b in 0..=a {
            if self.shells[a].species != self.shells[b].species { continue; }
            let p = make_pair(&self.shells, &self.xyz, a, b, generic);
            if p.n > 0 { v.push(p); }
        } }
        let mut buf = vec![0.0; 49 * 52];
        let mut fix = [0.0; 256];
        let mut w = Scratch::new();
        let keep = core::mem::replace(&mut self.prim, 0.0); // exact Schwarz bounds, also for weak pairs
        for i in 0..v.len() {
            let k = v[i].kind;
            let mut m = 0.0f64;
            if k == 3 { unsafe { eri_gen(self, &v[i], &v[i], &mut w, &mut buf); } let g = v[i].g.as_ref().unwrap(); for j in 0..g.nf { m = m.max(buf[j * g.nfp + j].abs()); } }
            else { unsafe { eri_fn(k, k)(self, &v[i], &v[i], &mut fix); } let n = NFUN[k]; for j in 0..n { m = m.max(fix[j * n + j].abs()); } }
            v[i].bound = m.sqrt();
        }
        self.prim = keep;
        // high angular momentum first, then decreasing Schwarz bounds
        v.sort_by(|x, y| (y.kind, y.bound).partial_cmp(&(x.kind, x.bound)).unwrap());
        self.pairs = v;
    }
    // (ij|kl) for ij >= kl over numbered pairs, tri(np) values. Every retained element is written once, skipped ones stay zero.
    pub fn eri(&self, out: &mut [f64]) -> usize {
        self.field_integrals(out, false)
    }
    // Each positive species represents a single distinguishable nucleus.
    // Its self block cancels exactly in the coupled Hamiltonian. The raw
    // integral ABI and ordinary Coulomb/exchange maps still need this block.
    fn field_integrals(&self, out: &mut [f64], coupled_only: bool) -> usize {
        for x in out.iter_mut() { *x = 0.0; }
        let to = Shared(out.as_mut_ptr());
        let labels: Vec<Vec<usize>> = self.pairs.iter().map(|p| p.aos(&self.shells).iter().map(|&(i, j)| if i == NONE || j == NONE { NONE } else { self.pair(i, j) }).collect()).collect();
        let np = self.pairs.len();
        let done = share(self.threads, np, || (Scratch::new(), vec![0.0; 49 * 52], [0.0; 256], 0usize), |(w, buf, fix, done), i| {
            let to = &to;
            let p = &self.pairs[i];
            let bi = &labels[i];
            let species = self.shells[p.a].species;
            let mut j = i;
            while j < np {
                let q = &self.pairs[j];
                if p.bound * q.bound < self.cut { // the rest of this class is smaller still
                    while j < np && self.pairs[j].kind == q.kind { j += 1; }
                    continue;
                }
                if coupled_only && species != 0 && self.shells[q.a].species == species {
                    j += 1;
                    continue;
                }
                let ki = &labels[j];
                let (v, st): (&[f64], usize) = if p.kind == 3 { unsafe { eri_gen(self, p, q, w, buf); } (&buf[..], q.g.as_ref().unwrap().nfp) }
                    else { unsafe { eri_fn(p.kind, q.kind)(self, p, q, fix); } (&fix[..], NFUN[q.kind]) };
                *done += 1;
                if p.kind == 3 && q.kind < 3 {
                    let ao = &q.g.as_ref().unwrap().ao;
                    for (m, &u) in bi.iter().enumerate() { for (k, &(a, b)) in ao.iter().enumerate() { unsafe { *to.0.add(idx(u, self.pair(a as usize, b as usize))) = v[m * st + k]; } } }
                } else {
                    for (m, &u) in bi.iter().enumerate() { if u == NONE { continue; } for (k, &x) in ki.iter().enumerate() { if x != NONE { unsafe { *to.0.add(idx(u, x)) = v[m * st + k]; } } } }
                }
                j += 1;
            }
        });
        done.iter().map(|d| d.3).sum()
    }
    // d/dR of 1/2 sum_J w X_ij X_kl (ij|kl) - 1/2 sum_K w (X_ik X_jl + X_il X_jk) (ij|kl) + 1/2 sum ns (ij|kl).
    // RHF: J = [(D, 1)], K = [(D, cx/4)]. UHF: J = [(Da + Db, 1)], K = [(Da, 1/2), (Db, 1/2)]. ns is packed like the integrals.
    pub fn grad2(&self, js: &[(&[f64], f64)], ks: &[(&[f64], f64)], ns2: Option<&[f64]>, tol: f64, g: &mut [f64]) -> f64 {
        self.grad2_impl(js, ks, ns2, tol, g, false)
    }
    fn grad2_impl(&self, js: &[(&[f64], f64)], ks: &[(&[f64], f64)], ns2: Option<&[f64]>, tol: f64, g: &mut [f64], coupled: bool) -> f64 {
        let n = self.nao;
        let kx = ks.iter().fold(0.0f64, |m, k| m.max(k.1.abs()));
        let floor = ns2.map_or(0.0, |x| x.iter().fold(0.0f64, |m, v| m.max(v.abs())));
        let ns = self.shells.len();
        let mut dmax = vec![0.0f64; ns * ns];
        for a in 0..ns { for b in 0..ns { let mut m = 0.0f64;
            for i in &self.shells[a].f { for j in &self.shells[b].f { let k = i.ao * n + j.ao; for d in js.iter().chain(ks) { m = m.max(d.0[k].abs()); } } }
            dmax[a * ns + b] = m; } }
        let np = self.pairs.len();
        let parts = share(self.threads, np, || (Scratch::new(), vec![0.0; 49 * 52], [0.0; 256], vec![0.0; g.len()], 0.0), |(w, buf, gam, g, energy), i| {
            let p = &self.pairs[i];
            let bi = p.aos(&self.shells);
            let mut f = [0.0; 12];
            let species = self.shells[p.a].species;
            for j in i..np {
                let q = &self.pairs[j];
                // The nuclear diagonal cancels term by term, even for a
                // delocalised species. No full-size density per nucleus.
                if coupled && species != 0 && self.shells[q.a].species == species { continue; }
                let b = p.bound * q.bound;
                if b < tol * 1e-3 { continue; }
                let m = |x: usize, y: usize| dmax[x * ns + y];
                let dm = (m(p.a, p.b) * m(q.a, q.b)).max(2.0 * kx * m(p.a, q.a) * m(p.b, q.b)).max(2.0 * kx * m(p.a, q.b) * m(p.b, q.a)).max(floor);
                if b * dm < tol { continue; }
                let (ca, cb, cc, cd) = (self.shells[p.a].center, self.shells[p.b].center, self.shells[q.a].center, self.shells[q.b].center);
                if ca == cb && cc == cd && ca == cc { continue; }
                let deg = 0.5 * (if p.a == p.b { 1.0 } else { 2.0 }) * (if q.a == q.b { 1.0 } else { 2.0 }) * (if i == j { 1.0 } else { 2.0 });
                let value = |a: usize, bb: usize, c: usize, d: usize| { let mut v = 0.0; for (s, w) in js { v += w * s[a * n + bb] * s[c * n + d]; }
                    if kx != 0.0 { for (s, w) in ks { v -= w * (s[a * n + c] * s[bb * n + d] + s[a * n + d] * s[bb * n + c]); } }
                    if let Some(x) = ns2 { v += x[idx(self.pair(a, bb), self.pair(c, d))]; } deg * v };
                let tau = (GPRIM * tol / dm.max(1e-3)).max(self.prim); // neglected primitives, weighted by this density
                *energy += if p.kind == 3 {
                    let gq = q.g.as_ref().unwrap();
                    for (x, &(a, bb)) in bi.iter().enumerate() { for (y, &(c, d)) in gq.ao.iter().enumerate() { buf[x * gq.nfp + y] = value(a, bb, c as usize, d as usize); } }
                    unsafe { grad_gen(self, p, q, w, buf, tau, &mut f) }
                } else {
                    let nk = NFUN[q.kind];
                    for (x, &(a, bb)) in bi.iter().enumerate() { for (y, (c, d)) in q.labels(&self.shells).enumerate() { gam[x * nk + y] = if a == NONE || bb == NONE || c == NONE || d == NONE { 0.0 } else { value(a, bb, c, d) }; } }
                    unsafe { grad_fn(p.kind, q.kind)(self, p, q, gam, tau, &mut f) }
                };
                for (t, &at) in [ca, cb, cc, cd].iter().enumerate() { for x in 0..3 { g[3 * at + x] += f[3 * t + x]; } }
            }
        });
        let mut e = 0.0;
        for p in &parts { e += p.4; for k in 0..g.len() { g[k] += p.3[k]; } }
        e
    }
}
impl Pair {
    #[inline(always)] fn labels<'a>(&self, sh: &'a [Shell]) -> impl Iterator<Item = (usize, usize)> + 'a {
        let (a, b) = (sh[self.a].ao, sh[self.b].ao);
        let (n, w) = (NFUN[self.kind], if self.kind == 2 { 4 } else { 1 });
        (0..n).map(move |m| (a[m / w], b[m % w]))
    }
}
