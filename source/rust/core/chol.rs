// Compressed integrals (pivoted Cholesky vectors) and integral-direct builds behind Fields.
impl Ctx {
    unsafe fn block(&self, p: &Pair, q: &Pair, w: &mut Scratch, buf: &mut Vec<f64>, fix: &mut [f64; 256]) -> usize { // p.kind >= q.kind; returns the row stride
        if p.kind == 3 { eri_gen(self, p, q, w, buf); q.g.as_ref().unwrap().nfp } else { eri_fn(p.kind, q.kind)(self, p, q, fix); buf[..256].copy_from_slice(fix); NFUN[q.kind] }
    }
    fn functions(&self, p: &Pair, wide: bool) -> Vec<(usize, usize)> { if wide && p.kind < 3 { p.g.as_ref().unwrap().ao.iter().map(|&(a, b)| (a as usize, b as usize)).collect() } else { p.aos(&self.shells) } }
    // Vectors b[r][mu nu] with (mu nu|la si) = sum_r b b to within tol on every diagonal element.
    pub fn cholesky(&self, tol: f64, limit: usize) -> Option<(usize, Vec<f64>)> {
        let np = self.np;
        let (mut w, mut buf, mut fix) = (Scratch::new(), vec![0.0; 49 * 52], [0.0; 256]);
        let lab: Vec<Vec<(usize, usize)>> = self.pairs.iter().map(|p| self.functions(p, false)).collect();
        let mut diag = vec![0.0; np];
        let mut owner = vec![(0usize, 0usize); np];
        for (i, p) in self.pairs.iter().enumerate() { let st = unsafe { self.block(p, p, &mut w, &mut buf, &mut fix) };
            for (m, &(a, b)) in lab[i].iter().enumerate() { if a != NONE && b != NONE { let k = self.pair(a, b); diag[k] = buf[m * st + m]; owner[k] = (i, m); } } }
        let mut v: Vec<f64> = Vec::new();
        let mut rank = 0;
        loop {
            let (top, &dmax) = diag.iter().enumerate().max_by(|a, b| a.1.partial_cmp(b.1).unwrap())?;
            if dmax < tol { return Some((rank, v)); }
            let j = owner[top].0;
            let q = &self.pairs[j];
            let mut seen: Vec<usize> = Vec::new();
            let cols: Vec<(usize, usize)> = lab[j].iter().enumerate().filter_map(|(m, &(a, b))| { if a == NONE || b == NONE { return None; } let k = self.pair(a, b);
                if diag[k] < (0.03 * dmax).max(tol) || seen.contains(&k) { return None; } seen.push(k); Some((m, k)) }).collect();
            let nc = cols.len();
            let part = share(self.threads, self.pairs.len(), || (Scratch::new(), vec![0.0; 49 * 52], [0.0; 256], Vec::<(usize, Vec<f64>)>::new()), |(w, buf, fix, out), i| {
                let p = &self.pairs[i];
                if p.bound * q.bound < tol * 1e-3 { return; }
                let (hi, lo, flip) = if p.kind >= q.kind { (p, q, false) } else { (q, p, true) };
                let st = unsafe { self.block(hi, lo, w, buf, fix) };
                // a generic bra addresses s and sp kets through their plain function lists
                let (lp, lq) = (if hi.kind == 3 { self.functions(p, true) } else { lab[i].clone() }, if hi.kind == 3 { self.functions(q, true) } else { lab[j].clone() });
                for (m, &(a, b)) in lp.iter().enumerate() { if a == NONE || b == NONE { continue; }
                    let row = cols.iter().map(|&(_, k)| { let f = lq.iter().position(|&(a, b)| a != NONE && b != NONE && self.pair(a, b) == k).unwrap(); if flip { buf[f * st + m] } else { buf[m * st + f] } }).collect();
                    out.push((self.pair(a, b), row)); }
            });
            let mut m = vec![0.0; nc * np];
            for p in part { for (k, row) in p.3 { for c in 0..nc { m[c * np + k] = row[c]; } } }
            for c in 0..nc { for r in 0..rank { let x = v[r * np + cols[c].1]; unsafe { axpy(-x, v.as_ptr().add(r * np), m.as_mut_ptr().add(c * np), np); } } }
            let mut left: Vec<usize> = (0..nc).collect();
            while let Some((at, &c)) = left.iter().enumerate().max_by(|a, b| diag[cols[*a.1].1].partial_cmp(&diag[cols[*b.1].1]).unwrap()) {
                left.swap_remove(at);
                let k = cols[c].1;
                let d = m[c * np + k];
                if d < tol || rank == limit { if rank == limit { return None; } continue; }
                let f = d.sqrt().recip();
                let x: Vec<f64> = m[c * np..(c + 1) * np].iter().map(|y| y * f).collect();
                for i in 0..np { diag[i] = (diag[i] - x[i] * x[i]).max(0.0); }
                diag[k] = 0.0;
                for &o in &left { let y = x[cols[o].1]; unsafe { axpy(-y, x.as_ptr(), m.as_mut_ptr().add(o * np), np); } }
                v.extend_from_slice(&x);
                rank += 1;
            }
        }
    }
    // J and general K from the vectors
    fn vectors(&self, b: &[f64], rank: usize, ds: &[Vec<f64>], exchange: bool) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let (n, np, nd) = (self.nao, self.np, ds.len());
        let pk: Vec<Vec<f64>> = ds.iter().map(|d| self.pack(d)).collect();
        let parts = share(self.threads, rank, || (vec![vec![0.0; np]; nd], vec![vec![0.0; if exchange { n * n } else { 0 }]; nd]), |(j, k), r| {
            let v = &b[r * np..(r + 1) * np];
            for s in 0..nd { add_to(ip(v, &pk[s]), v, &mut j[s]); }
            if exchange { let m = self.unpack(v, 1.0); for s in 0..nd { add_to(1.0, &mul(&m, &mul(&ds[s], &m, n, n, n, false), n, n, n, false), &mut k[s]); } }
        });
        let sum = |f: &dyn Fn(&(Vec<Vec<f64>>, Vec<Vec<f64>>)) -> &Vec<f64>| { let mut o = f(&parts[0]).clone(); for p in &parts[1..] { add_to(1.0, f(p), &mut o); } o };
        ((0..nd).map(|s| self.unpack(&sum(&|p| &p.0[s]), 1.0)).collect(), if exchange { (0..nd).map(|s| sum(&|p| &p.1[s])).collect() } else { Vec::new() })
    }
    // The mean field of determinants, exchange through the occupied rows
    fn vectors_occupied(&self, b: &[f64], rank: usize, d: &[Vec<f64>], orb: &[Vec<f64>], occ: &[usize], cx: f64) -> Vec<Vec<f64>> {
        let (n, np, ns) = (self.nao, self.np, d.len());
        let mut total = self.pack(&d[0]);
        for x in &d[1..] { add_to(1.0, &self.pack(x), &mut total); }
        let parts = share(self.threads, rank, || (vec![0.0; np], vec![vec![0.0; n * n]; ns]), |(j, k), r| {
            let v = &b[r * np..(r + 1) * np];
            add_to(ip(v, &total), v, j);
            if cx == 0.0 { return; }
            let m = self.unpack(v, 1.0);
            for s in 0..ns { let y = mul(&orb[s], &m, occ[s], n, n, false);
                for i in 0..occ[s] { let r = &y[i * n..(i + 1) * n]; for a in 0..n { add_to(r[a], &r[..a + 1], &mut k[s][a * n..a * n + a + 1]); } } }
        });
        let mut j = vec![0.0; np];
        let mut k = vec![vec![0.0; n * n]; ns];
        for p in &parts { add_to(1.0, &p.0, &mut j); for s in 0..ns { add_to(1.0, &p.1[s], &mut k[s]); } }
        let j = self.unpack(&j, 1.0);
        k.iter().map(|k| { let mut o = j.clone(); for a in 0..n { for b in 0..=a { let v = j[a * n + b] - cx * k[a * n + b]; o[a * n + b] = v; o[b * n + a] = v; } } o }).collect()
    }
    // J and general K from freshly computed integrals; nothing is stored
    pub fn direct(&self, ds: &[Vec<f64>], exchange: bool) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let (n, nd) = (self.nao, ds.len());
        let sym: Vec<Vec<f64>> = ds.iter().map(|d| { let mut s = transpose(d, n); add_to(1.0, d, &mut s); s }).collect();
        let top = ds.iter().flatten().fold(1.0f64, |m, x| m.max(x.abs()));
        let np = self.pairs.len();
        let parts = share(self.threads, np, || (Scratch::new(), vec![0.0; 49 * 52], [0.0; 256], vec![vec![0.0; n * n]; nd], vec![vec![0.0; if exchange { n * n } else { 0 }]; nd]), |(w, buf, fix, j, k), i| {
            let p = &self.pairs[i];
            let lp = self.functions(p, false);
            for h in i..np {
                let q = &self.pairs[h];
                if p.bound * q.bound * top < self.cut { continue; }
                let st = unsafe { self.block(p, q, w, buf, fix) };
                let lq = self.functions(q, p.kind == 3);
                let f = if p.a == p.b { 0.5 } else { 1.0 } * if q.a == q.b { 0.5 } else { 1.0 } * if i == h { 0.5 } else { 1.0 };
                for (m, &(a, b)) in lp.iter().enumerate() { if a == NONE || b == NONE { continue; } for (l, &(c, e)) in lq.iter().enumerate() {
                    if c == NONE || e == NONE { continue; }
                    let x = f * buf[m * st + l];
                    for s in 0..nd {
                        j[s][a * n + b] += x * sym[s][c * n + e]; j[s][c * n + e] += x * sym[s][a * n + b];
                        if exchange { let (d, k) = (&ds[s], &mut k[s]);
                            k[a * n + c] += x * d[b * n + e]; k[a * n + e] += x * d[b * n + c]; k[b * n + c] += x * d[a * n + e]; k[b * n + e] += x * d[a * n + c];
                            k[c * n + a] += x * d[e * n + b]; k[e * n + a] += x * d[c * n + b]; k[c * n + b] += x * d[e * n + a]; k[e * n + b] += x * d[c * n + a]; }
                    }
                } }
            }
        });
        let j = (0..nd).map(|s| { let mut o = vec![0.0; n * n]; for p in &parts { add_to(1.0, &p.3[s], &mut o); } let t = transpose(&o, n); add_to(1.0, &t, &mut o); o }).collect();
        let k = if exchange { (0..nd).map(|s| { let mut o = vec![0.0; n * n]; for p in &parts { add_to(1.0, &p.4[s], &mut o); } o }).collect() } else { Vec::new() };
        (j, k)
    }
}
