// Nuclear-electronic Hartree-Fock: closed-shell electrons and distinguishable quantum nuclei, one per species.
// Quantum nuclei carry zero classical charge; their basis functions form species 1, 2, ... after the electrons.
pub struct Neo { pub scf: Scf, pub first: Vec<usize>, pub pairs: usize }
pub fn neo(c: &Ctx, f: &Fields, pairs: usize, mass: &[f64], guess: &[f64], nuc: f64, conv: f64, maxit: usize) -> Option<Neo> {
    let (n, nn) = (c.nao, c.nao * c.nao);
    let ne = c.electrons();
    let mut one = vec![0.0; 6 * nn];
    { let (s, r) = one.split_at_mut(nn); let (t, r) = r.split_at_mut(nn); let (v, d) = r.split_at_mut(nn); c.one(s, t, v, d); }
    let mut first = vec![0, ne];
    for s in 1..=mass.len() { first.push(first[s] + c.species.iter().filter(|x| **x == s).count()); }
    let cut = |m: &[f64], a: usize, k: usize| -> Vec<f64> { (0..k * k).map(|i| m[(a + i / k) * n + a + i % k]).collect() };
    let blocks: Vec<Block> = (0..=mass.len()).map(|s| {
        let (a, k) = (first[s], first[s + 1] - first[s]);
        let (sm, t, v) = (cut(&one[..nn], a, k), cut(&one[nn..2 * nn], a, k), cut(&one[2 * nn..3 * nn], a, k));
        // a nucleus of mass m has kinetic energy T / m and is repelled where an electron is attracted
        let h = if s == 0 { t.iter().zip(&v).map(|(t, v)| t + v).collect() } else { t.iter().zip(&v).map(|(t, v)| t / mass[s - 1] - v).collect() };
        Block { n: k, at: a, s: sm, h, occ: if s == 0 { pairs } else { 1 }, w: if s == 0 { 2.0 } else { 1.0 } }
    }).collect();
    // Ctx numbers pairs in species order. Pack each block directly so no
    // off-species density or potential is allocated in the SCF loop.
    let map = f.map(Map::Coupled(1.0));
    let mut ends = vec![usize::MAX; tri(ne)];
    for b in &blocks[1..] {
        let start = ends.len();
        ends.resize(start + tri(b.n), start.next_multiple_of(2 * N));
    }
    debug_assert_eq!(ends.len(), c.np);
    let field = |d: &[Vec<f64>], _: Option<&[Vec<f64>]>| {
        let mut packed = Vec::with_capacity(c.np);
        for (b, p) in blocks.iter().zip(d) {
            for i in 0..b.n {
                for j in 0..i { packed.push(p[i*b.n+j] + p[j*b.n+i]); }
                packed.push(p[i*b.n+i]);
            }
        }
        let mut y = vec![0.0; c.np];
        spmv_prefix(&map, &packed, &mut y, c.threads, &ends);
        let mut at = 0;
        let v: Vec<Vec<f64>> = blocks.iter().map(|b| {
            let mut p = vec![0.0; b.n*b.n];
            for i in 0..b.n {
                for j in 0..=i {
                    p[i*b.n+j] = y[at];
                    p[j*b.n+i] = y[at];
                    at += 1;
                }
            }
            p
        }).collect();
        let e = 0.5 * d.iter().zip(&v).map(|(d, v)| ip(d, v)).sum::<f64>();
        (v, e)
    };
    // nuclear orbitals of the electronic guess
    let mut d = vec![guess.to_vec()];
    for b in &blocks[1..] { d.push(vec![0.0; b.n * b.n]); }
    let (v, _) = field(&d, None);
    for (k, b) in blocks.iter().enumerate().skip(1) {
        let (w, u) = eigh(&b.s, b.n)?;
        let mut x = vec![0.0; b.n * b.n];
        for q in 0..b.n { let r = &u[q * b.n..(q + 1) * b.n]; let s = w[q].sqrt().recip(); for i in 0..b.n { add_to(s * r[i], r, &mut x[i * b.n..(i + 1) * b.n]); } }
        let h: Vec<f64> = b.h.iter().zip(&v[k]).map(|(a, b)| a + b).collect();
        let (_, q) = eigh(&mul(&x, &mul(&h, &x, b.n, b.n, b.n, false), b.n, b.n, b.n, false), b.n)?;
        d[k] = density(&mul(&q, &x, b.n, b.n, b.n, false), b.n, 1, 1.0);
    }
    let scf = scf(&blocks, &field, None, Guess::Density(d), nuc, conv, 1e-10, maxit)?;
    Some(Neo { scf, first, pairs })
}
impl Neo {
    // The basis centre of a quantum nucleus moves with its nuclear functions and the electronic functions placed there.
    pub fn gradient(&self, c: &Ctx, mass: &[f64], tol: f64, g: &mut [f64]) {
        let (n, nn) = (c.nao, c.nao * c.nao);
        let (mut pt, mut pv, mut w, mut q, mut e) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
        for s in 0..self.scf.d.len() {
            let (a, k) = (self.first[s], self.first[s + 1] - self.first[s]);
            for i in 0..k { for j in 0..k {
                let (x, d) = ((a + i) * n + a + j, self.scf.d[s][i * k + j]);
                if s == 0 { pt[x] = d; pv[x] = d; q[x] = -d; e[x] = d; } else { pt[x] = d / mass[s - 1]; pv[x] = -d; q[x] = d; }
            } }
            // energy-weighted density of the occupied orbitals
            let (c, ev, w0) = (&self.scf.c[s], &self.scf.e[s], if s == 0 { 2.0 } else { 1.0 });
            let count = if s == 0 { self.pairs } else { 1 };
            for m in 0..count { let r = &c[m * k..(m + 1) * k]; for i in 0..k { add_to(w0 * ev[m] * r[i], r, &mut w[(a + i) * n + a..(a + i) * n + a + k]); } }
        }
        c.grad1(&pt, &pv, &w, g);
        // 1/2 Q Q with charge-weighted densities, without the interaction of a single nucleus with itself
        c.grad2_impl(&[(&q, 1.0)], &[(&e, 0.25)], None, tol, g, true);
    }
}
