// Integral transformation for correlated, configuration-interaction and quantum-computing Hamiltonians.
// Coefficient blocks are rows = orbitals.
pub struct Half { pub n34: usize, pub z: Vec<f64> } // z[rs][mu nu] = (mu nu | r s)
impl Ctx {
    pub fn half(&self, raw: &[f64], c3: &[f64], c4: &[f64]) -> Half {
        let (n, np) = (self.nao, self.np);
        let (n3, n4) = (c3.len() / n, c4.len() / n);
        let mut z = vec![0.0; n3 * n4 * np];
        let to = Shared(z.as_mut_ptr());
        share(self.threads, np, || vec![0.0; np], |row, p| { let to = &to;
            row[..=p].copy_from_slice(&raw[tri(p)..tri(p) + p + 1]);
            for q in p + 1..np { row[q] = raw[tri(q) + p]; }
            let h = mul(c3, &self.unpack(row, 1.0), n3, n, n, false);
            for r in 0..n3 { for s in 0..n4 { unsafe { *to.0.add((r * n4 + s) * np + p) = ip(&h[r * n..(r + 1) * n], &c4[s * n..(s + 1) * n]); } } }
        });
        Half { n34: n3 * n4, z }
    }
    // (pq|rs) as a [n1 n2][n3 n4] matrix
    pub fn full(&self, h: &Half, c1: &[f64], c2: &[f64]) -> Vec<f64> {
        let (n, np) = (self.nao, self.np);
        let (n1, n2) = (c1.len() / n, c2.len() / n);
        let mut o = vec![0.0; n1 * n2 * h.n34];
        let to = Shared(o.as_mut_ptr());
        share(self.threads, h.n34, || (), |_, x| { let to = &to;
            let t = mul(c1, &self.unpack(&h.z[x * np..(x + 1) * np], 1.0), n1, n, n, false);
            for p in 0..n1 { for q in 0..n2 { unsafe { *to.0.add((p * n2 + q) * h.n34 + x) = ip(&t[p * n..(p + 1) * n], &c2[q * n..(q + 1) * n]); } } }
        });
        o
    }
}
