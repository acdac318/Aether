// Configuration-interaction singles on a closed-shell Hartree-Fock reference: energies, transition dipoles, state gradients.
pub struct Cis { pub w: Vec<f64>, pub x: Vec<Vec<f64>>, pub dipole: Vec<[f64; 3]>, pub triplet: bool }
// 2 J[T] - K[T] for singlets, -K[T] for triplets, T not symmetric
fn singles(f: &Fields, t: &[f64], triplet: bool) -> Vec<f64> {
    if let Store::Packed = f.store {
        let mut w = f.apply(if triplet { Map::HalfExchange } else { Map::Fock(1.0) }, t);
        let s = if triplet { -2.0 } else { 2.0 };
        for x in w.iter_mut() { *x *= s; }
        add_to(-1.0, &f.apply(Map::Twist, t), &mut w);
        return w;
    }
    let (j, k) = f.jk(&[t.to_vec()], false, true);
    (0..t.len()).map(|i| if triplet { 0.0 } else { 2.0 * j[0][i] } - k[0][i]).collect()
}
pub fn cis(c: &Ctx, f: &Fields, r: &Reference, roots: usize, triplet: bool, tol: f64) -> Option<Cis> {
    let (n, o) = (c.nao, r.occ[0]);
    let v = n - o;
    let (co, cv) = r.scf.c[0].split_at(o * n);
    let e = &r.scf.e[0];
    let gap: Vec<f64> = (0..o * v).map(|k| e[o + k % v] - e[k / v]).collect();
    if let Store::Packed = f.store { f.prepare(&[if triplet { Map::HalfExchange } else { Map::Fock(1.0) }, Map::Twist]); }
    let (w, x) = davidson(&gap, roots, tol, |list| list.iter().map(|x| {
        let t = mul(co, &mul(x, cv, o, v, n, false), n, o, n, true);
        let h = mul(co, &singles(f, &t, triplet), o, n, n, false);
        let mut y = vec![0.0; o * v];
        for i in 0..o { for a in 0..v { y[i * v + a] = gap[i * v + a] * x[i * v + a] + ip(&h[i * n..(i + 1) * n], &cv[a * n..(a + 1) * n]); } }
        y
    }).collect())?;
    let dipole = x.iter().map(|x| { let t = mul(co, &mul(x, cv, o, v, n, false), n, o, n, true); let mut d = [0.0; 3];
        if !triplet { for k in 0..3 { d[k] = -core::f64::consts::SQRT_2 * ip(&t, &r.one[(3 + k) * n * n..(4 + k) * n * n]); } } d }).collect();
    Some(Cis { w, x, dipole, triplet })
}
impl Cis {
    // Gradient of the total energy of one state: a difference density, its orbital response, and the transition density
    pub fn gradient(&self, k: usize, c: &Ctx, f: &Fields, r: &Reference, tol: f64, g: &mut [f64]) -> Option<()> {
        let (n, o) = (c.nao, r.occ[0]);
        let v = n - o;
        let (cc, e, x) = (&r.scf.c[0], &r.scf.e[0], &self.x[k]);
        let (co, cv) = cc.split_at(o * n);
        let mut p = vec![0.0; n * n];
        for i in 0..o { for j in 0..o { p[i * n + j] = -ip(&x[i * v..(i + 1) * v], &x[j * v..(j + 1) * v]); } }
        for a in 0..v { for b in 0..v { p[(o + a) * n + o + b] = (0..o).map(|i| x[i * v + a] * x[i * v + b]).sum(); } }
        let xv = mul(x, cv, o, v, n, false); // [i][nu]
        let t = mul(co, &xv, n, o, n, true);
        let w = singles(f, &t, self.triplet);
        // d(T : W[T]) / dU: 2 (p|W|X C_v) for occupied, 2 (X C_o|W|p) for virtual columns
        let (left, right) = (mul(&w, &transpose_rect(&xv, o, n), n, n, o, false), mul(&mul(x, co, v, o, n, true), &w, v, n, n, false));
        let mut y = vec![0.0; n * n];
        for q in 0..n { let row = &cc[q * n..(q + 1) * n];
            for i in 0..o { y[q * n + i] = 2.0 * (0..n).map(|u| row[u] * left[u * o + i]).sum::<f64>(); }
            for a in 0..v { y[q * n + o + a] = 2.0 * ip(row, &right[a * n..(a + 1) * n]); } }
        let (rel, wm) = relax(n, o, cc, e, p, &y, 1.0, &|d: &[f64]| f.mean(&[d.to_vec()], None, &r.occ, 1.0).remove(0))?;
        let mut d = r.scf.d[0].clone();
        add_to(1.0, &rel, &mut d);
        let tt = transpose(&t, n);
        let (s, a): (Vec<f64>, Vec<f64>) = t.iter().zip(&tt).map(|(x, y)| (0.5 * (x + y), 0.5 * (x - y))).unzip();
        c.grad1(&d, &d, &wm, g);
        let mut js: Vec<(&[f64], f64)> = vec![(&d, 1.0), (&rel, -1.0)];
        if !self.triplet { js.push((&s, 4.0)); }
        c.grad2(&js, &[(&d, 0.25), (&rel, -0.25), (&s, 1.0), (&a, 1.0)], None, tol, g);
        Some(())
    }
}
fn transpose_rect(a: &[f64], m: usize, n: usize) -> Vec<f64> { let mut t = vec![0.0; m * n]; for i in 0..m { for j in 0..n { t[j * m + i] = a[i * n + j]; } } t }
