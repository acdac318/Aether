// Two-particle interactions. Mean fields, orbital response, excited states and multicomponent solvers all come here.
use std::cell::RefCell;
use std::rc::Rc;
// Linear maps from a packed density to a packed potential, made from one set of integrals.
#[derive(Clone, Copy, PartialEq)]
pub enum Map {
    Coulomb,       // J[D]
    Fock(f64),     // J[D] - cx K[D] / 2
    HalfExchange,  // K[D] / 2 for symmetric D
    Twist,         // K[D] for antisymmetric D
    Coupled(f64),  // charge-weighted: Fock(cx) for electrons, attraction to quantum nuclei, repulsion between distinct nuclei
}
pub enum Store { Packed, Vectors(usize, Vec<f64>), Direct }
pub struct Fields<'a> { pub c: &'a Ctx, pub store: Store, maps: RefCell<Vec<(Map, Rc<Vec<f64>>)>> }

impl Ctx {
    pub fn electrons(&self) -> usize { self.species.iter().filter(|s| **s == 0).count() }
    pub fn pack(&self, d: &[f64]) -> Vec<f64> { let n = self.nao; let mut v = Vec::with_capacity(self.np); for i in 0..n { for j in 0..=i { if self.species[i] == self.species[j] { v.push(if i == j { d[i * n + i] } else { d[i * n + j] + d[j * n + i] }); } } } v }
    pub fn unpack(&self, v: &[f64], sign: f64) -> Vec<f64> { let n = self.nao; let mut o = vec![0.0; n * n]; let mut k = 0; for i in 0..n { for j in 0..=i { if self.species[i] == self.species[j] { o[j * n + i] = sign * v[k]; o[i * n + j] = v[k]; k += 1; } } } o }
    fn transform(&self, kind: Map, v: &mut [f64]) {
        let (n, th) = (self.electrons(), self.threads);
        let e = &mut v[..tri(tri(n))];
        match kind {
            Map::Coulomb => {}
            Map::Fock(cx) => to_rhf(e, n, cx, th),
            Map::HalfExchange => to_exchange(e, n, th),
            Map::Twist => pairings(e, n, th, |x, y, z| (y - z, x - z, x - y)),
            Map::Coupled(cx) => {
                to_rhf(e, n, cx, th);
                let mut of = Vec::with_capacity(self.np); // species of every pair
                for i in 0..self.nao { for j in 0..=i { if self.species[i] == self.species[j] { of.push(self.species[i]); } } }
                for p in tri(n)..self.np { for q in 0..=p { let x = &mut v[tri(p) + q]; if of[q] == 0 { *x = -*x; } else if of[q] == of[p] { *x = 0.0; } } }
            }
        }
    }
}
impl<'a> Fields<'a> {
    pub fn new(c: &'a Ctx, store: Store) -> Fields<'a> { Fields { c, store, maps: RefCell::new(Vec::new()) } }
    // Build several maps from one evaluation of the integrals.
    pub fn prepare(&self, kinds: &[Map]) {
        let missing: Vec<Map> = kinds.iter().copied().filter(|k| !self.maps.borrow().iter().any(|m| m.0 == *k)).collect();
        if missing.is_empty() { return; }
        let mut raw = vec![0.0; tri(self.c.np)];
        self.c.field_integrals(&mut raw, missing.iter().all(|k| matches!(k, Map::Coupled(_))));
        for (i, k) in missing.iter().enumerate() {
            let mut v = if i + 1 == missing.len() { core::mem::take(&mut raw) } else { raw.clone() };
            self.c.transform(*k, &mut v);
            self.maps.borrow_mut().push((*k, Rc::new(v)));
        }
    }
    pub fn map(&self, k: Map) -> Rc<Vec<f64>> { self.prepare(&[k]); self.maps.borrow().iter().find(|m| m.0 == k).unwrap().1.clone() }
    pub fn forget(&self, k: Map) { self.maps.borrow_mut().retain(|m| m.0 != k); }
    pub fn stored(&self) -> usize { self.maps.borrow().iter().map(|m| m.1.len()).sum::<usize>() + if let Store::Vectors(_, b) = &self.store { b.len() } else { 0 } }
    // One matrix-vector product per density
    pub fn apply(&self, k: Map, d: &[f64]) -> Vec<f64> {
        let m = self.map(k);
        let n = self.c.nao;
        let mut y = vec![0.0; self.c.np];
        if k == Map::Twist {
            let mut v = Vec::with_capacity(self.c.np);
            for i in 0..n { for j in 0..=i { if self.c.species[i] == self.c.species[j] { v.push(if i == j { 0.0 } else { 0.5 * (d[i * n + j] - d[j * n + i]) }); } } }
            spmv(&m, &v, &mut y, self.c.threads);
            return self.c.unpack(&y, -1.0);
        }
        spmv(&m, &self.c.pack(d), &mut y, self.c.threads);
        self.c.unpack(&y, 1.0)
    }
    // J[D] and, if asked for, K[D] of arbitrary real matrices
    pub fn jk(&self, ds: &[Vec<f64>], symmetric: bool, exchange: bool) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        match &self.store {
            Store::Packed => {
                let mut kinds = vec![Map::Coulomb];
                if exchange { kinds.push(Map::HalfExchange); if !symmetric { kinds.push(Map::Twist); } }
                self.prepare(&kinds);
                let j = ds.iter().map(|d| self.apply(Map::Coulomb, d)).collect();
                let k = if exchange { ds.iter().map(|d| { let mut k = self.apply(Map::HalfExchange, d); for x in k.iter_mut() { *x *= 2.0; } if !symmetric { add_to(1.0, &self.apply(Map::Twist, d), &mut k); } k }).collect() } else { Vec::new() };
                (j, k)
            }
            Store::Vectors(r, b) => self.c.vectors(b, *r, ds, exchange),
            Store::Direct => self.c.direct(ds, exchange),
        }
    }
    // J - cx K / 2 for closed shells, J[Da + Db] - cx K[Ds] per spin otherwise. orb: occupied rows, used by the vectors.
    pub fn mean(&self, d: &[Vec<f64>], orb: Option<&[Vec<f64>]>, occ: &[usize], cx: f64) -> Vec<Vec<f64>> {
        let n = self.c.nao;
        if let (Store::Packed, 1) = (&self.store, d.len()) { return vec![self.apply(Map::Fock(cx), &d[0])]; }
        if let Store::Packed = &self.store {
            self.prepare(&[Map::Fock(1.0), Map::HalfExchange]);
            let (t, s): (Vec<f64>, Vec<f64>) = (0..n * n).map(|k| (d[0][k] + d[1][k], d[0][k] - d[1][k])).unzip();
            let (a, b) = (self.apply(Map::Fock(1.0), &t), self.apply(Map::HalfExchange, &s));
            return [-1.0, 1.0].iter().map(|x| a.iter().zip(&b).map(|(p, q)| p + x * q).collect()).collect();
        }
        if let (Store::Vectors(r, b), Some(o)) = (&self.store, orb) { return self.c.vectors_occupied(b, *r, d, o, occ, cx); }
        let (j, k) = self.jk(d, true, cx != 0.0);
        let total: Vec<f64> = (0..n * n).map(|i| j.iter().map(|j| j[i]).sum()).collect();
        let f = cx * if d.len() == 1 { 0.5 } else { 1.0 };
        (0..d.len()).map(|s| (0..n * n).map(|i| total[i] - if cx == 0.0 { 0.0 } else { f * k[s][i] }).collect()).collect()
    }
}
