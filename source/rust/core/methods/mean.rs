// Hartree-Fock and Kohn-Sham references. Everything numerical is shared; this file only says what they are made of.
pub struct Reference { pub scf: Scf, pub occ: Vec<usize>, pub one: Vec<f64>, pub grids: Vec<Grid>, pub mix: Mix, pub zs: Vec<usize>, pub rank: usize }
pub struct Plan { pub occ: Vec<usize>, pub mix: Mix, pub level: Option<usize>, pub coarse: Option<usize>, pub conv: f64, pub etol: f64, pub maxit: usize }
pub fn mean_field(c: &Ctx, f: &Fields, nat: usize, plan: &Plan, guess: Guess, nuc: f64) -> Option<Reference> {
    let (n, nn) = (c.nao, c.nao * c.nao);
    let mut one = vec![0.0; 6 * nn];
    { let (s, r) = one.split_at_mut(nn); let (t, r) = r.split_at_mut(nn); let (v, d) = r.split_at_mut(nn); c.one(s, t, v, d); }
    let h: Vec<f64> = (0..nn).map(|k| one[nn + k] + one[2 * nn + k]).collect();
    let zs: Vec<usize> = c.q[..nat].iter().map(|z| *z as usize).collect();
    let mut grids = Vec::new();
    if let Some(l) = plan.level { if let Some(k) = plan.coarse { if k < l { grids.push(Grid::new(&zs, &c.xyz[..nat], k, c.threads)); } } grids.push(Grid::new(&zs, &c.xyz[..nat], l, c.threads)); }
    let w = if plan.occ.len() == 1 { 2.0 } else { 1.0 };
    let blocks: Vec<Block> = plan.occ.iter().map(|&o| Block { n, at: 0, s: one[..nn].to_vec(), h: h.clone(), occ: o, w }).collect();
    let direct = Fields::new(c, Store::Direct);
    let compressed = matches!(f.store, Store::Vectors(..));
    let field = |f: &Fields, d: &[Vec<f64>], q: Option<&[Vec<f64>]>, g: Option<&Grid>| {
        let mut v = f.mean(d, q, &plan.occ, plan.mix[0]);
        let mut e = 0.5 * d.iter().zip(&v).map(|(d, v)| ip(d, v)).sum::<f64>();
        if let Some(g) = g { e += c.vxc(g, &plan.mix, &match q { Some(q) => Rho::Orbitals(&q[0], plan.occ[0]), None => Rho::Matrix(&d[0]) }, &mut v[0]).0; }
        (v, e)
    };
    let cheap = |d: &[Vec<f64>], q: Option<&[Vec<f64>]>| field(f, d, q, grids.first());
    let exact = |d: &[Vec<f64>], q: Option<&[Vec<f64>]>| field(if compressed { &direct } else { f }, d, q, grids.last());
    let scf = scf(&blocks, &cheap, if compressed || grids.len() > 1 { Some(&exact) } else { None }, guess, nuc, plan.conv, plan.etol, plan.maxit)?;
    Some(Reference { scf, occ: plan.occ.clone(), one, grids, mix: plan.mix, zs, rank: 0 })
}
impl Reference {
    pub fn total(&self) -> Vec<f64> { let mut t = self.scf.d[0].clone(); for d in &self.scf.d[1..] { add_to(1.0, d, &mut t); } t }
    pub fn gradient(&self, c: &Ctx, tol: f64, g: &mut [f64]) {
        let n = c.nao;
        let t = self.total();
        let spins = self.scf.d.len();
        let mut w = vec![0.0; n * n];
        for s in 0..spins { for m in 0..self.occ[s] { let r = &self.scf.c[s][m * n..(m + 1) * n]; let f = self.scf.e[s][m] * if spins == 1 { 2.0 } else { 1.0 }; for i in 0..n { add_to(f * r[i], r, &mut w[i * n..(i + 1) * n]); } } }
        c.grad1(&t, &t, &w, g);
        let k = self.mix[0] * if spins == 1 { 0.25 } else { 0.5 };
        let ks: Vec<(&[f64], f64)> = if k == 0.0 { vec![] } else { self.scf.d.iter().map(|d| (&d[..], k)).collect() };
        c.grad2(&[(&t, 1.0)], &ks, None, tol, g);
        if let Some(q) = self.grids.last() { c.xc_grad(q, &self.mix, &Rho::Orbitals(&self.scf.c[0], self.occ[0]), &self.zs, g); }
    }
}
