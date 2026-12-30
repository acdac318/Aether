// Densities, potentials and forces on a grid, block by block with every array in the cache.
const BLOCK: usize = 64;
struct Block { first: usize, n: usize, shells: Vec<u32>, rows: Vec<u32>, ao: Vec<f64> }
pub struct Grid { c: *const Ctx, n: usize, x: [Vec<f64>; 3], blocks: Vec<Block> }
unsafe impl Send for Grid {} unsafe impl Sync for Grid {}

// out[r] += sum_k a(k, r) rows[k], rows of BLOCK values, two outputs and four rows at a time
#[inline(always)] unsafe fn combine(out: *mut f64, no: usize, rows: *const f64, nk: usize, a: impl Fn(usize, usize) -> f64) {
    let row = |k: usize| rows.add(k * BLOCK);
    let mut r = 0;
    while r < no {
        let two = r + 1 < no;
        let (o, q) = (out.add(r * BLOCK), out.add((r + two as usize) * BLOCK));
        let mut k = 0;
        while k + 4 <= nk {
            let p = [row(k), row(k + 1), row(k + 2), row(k + 3)];
            let w = [0, 1, 2, 3].map(|i| V::splat(a(k + i, r)));
            let mut g = 0;
            if two {
                let u = [0, 1, 2, 3].map(|i| V::splat(a(k + i, r + 1)));
                while g < BLOCK {
                    let x = p.map(|p| V::load(p.add(g)));
                    V::load(o.add(g)).fma(w[0], x[0]).fma(w[1], x[1]).fma(w[2], x[2]).fma(w[3], x[3]).store(o.add(g));
                    V::load(q.add(g)).fma(u[0], x[0]).fma(u[1], x[1]).fma(u[2], x[2]).fma(u[3], x[3]).store(q.add(g));
                    g += N;
                }
            } else {
                while g < BLOCK { let x = p.map(|p| V::load(p.add(g))); V::load(o.add(g)).fma(w[0], x[0]).fma(w[1], x[1]).fma(w[2], x[2]).fma(w[3], x[3]).store(o.add(g)); g += N; }
            }
            k += 4;
        }
        while k < nk { for i in 0..1 + two as usize { let (w, p, o) = (V::splat(a(k, r + i)), row(k), out.add((r + i) * BLOCK)); let mut g = 0; while g < BLOCK { V::load(o.add(g)).fma(w, V::load(p.add(g))).store(o.add(g)); g += N; } } k += 1; }
        r += 1 + two as usize;
    }
}
// add(m, j, sum over the block of x[m] y[j]) for all rows, three by four in registers
#[inline(always)] unsafe fn products(x: *const f64, y: *const f64, k: usize, mut add: impl FnMut(usize, usize, f64)) {
    let mut m = 0;
    while m < k {
        let nm = 3.min(k - m);
        let p = [0, 1, 2].map(|i| x.add((m + i.min(nm - 1)) * BLOCK));
        let mut j = 0;
        while j < k {
            let nj = 4.min(k - j);
            let q = [0, 1, 2, 3].map(|i| y.add((j + i.min(nj - 1)) * BLOCK));
            let mut s = [[V::zero(); 4]; 3];
            let mut g = 0;
            while g < BLOCK {
                let a = p.map(|p| V::load(p.add(g)));
                for i in 0..4 { let b = V::load(q[i].add(g)); s[0][i] = s[0][i].fma(a[0], b); s[1][i] = s[1][i].fma(a[1], b); s[2][i] = s[2][i].fma(a[2], b); }
                g += N;
            }
            for i in 0..nm { for l in 0..nj { add(m + i, j + l, s[i][l].sum()); } }
            j += 4;
        }
        m += 3;
    }
}
struct Work { ao: Vec<f64>, psi: Vec<f64>, b: Vec<f64>, h: Vec<f64>, v: Vec<f64>, g: Vec<f64> }
impl Work { fn new() -> Work { Work { ao: Vec::new(), psi: Vec::new(), b: Vec::new(), h: Vec::new(), v: Vec::new(), g: Vec::new() } } }
fn room(v: &mut Vec<f64>, n: usize) { if v.len() < n { v.resize(n, 0.0); } }
fn zeros(v: &mut Vec<f64>, n: usize) { room(v, n); v[..n].fill(0.0); }

impl Grid {
    unsafe fn ctx(&self) -> &Ctx { &*self.c }
    // psi[component][orbital][point] of orbitals c[n][o]
    unsafe fn orbitals(b: &Block, ao: &[f64], c: *const f64, o: usize, comps: usize, psi: &mut Vec<f64>) {
        let k = b.rows.len();
        zeros(psi, comps * o * BLOCK);
        for q in 0..comps { combine(psi.as_mut_ptr().add(q * o * BLOCK), o, ao.as_ptr().add(q * k * BLOCK), k, |m, i| *c.add(b.rows[m] as usize * o + i)); }
    }
}
/// Points in [3][n] order. held: derivative order whose values stay in memory, -1 for none.
#[no_mangle] pub unsafe extern "C" fn fitted_grid_open(c: *const Ctx, n: usize, xyz: *const f64, held: isize) -> *mut Grid {
    let ctx = &*c;
    let mut g = Grid { c, n, x: [0, 1, 2].map(|x| std::slice::from_raw_parts(xyz.add(x * n), n).to_vec()), blocks: Vec::new() };
    let count = (n + BLOCK - 1) / BLOCK;
    let out: Vec<std::sync::Mutex<Option<Block>>> = (0..count).map(|_| std::sync::Mutex::new(None)).collect();
    let gr = &g;
    parallel(ctx.threads, count, || (vec![0u8; ctx.shells.len()], vec![0.0; 3 * BLOCK]), |(keep, p), k| {
        let first = k * BLOCK; let m = BLOCK.min(n - first);
        for x in 0..3 { p[x * m..(x + 1) * m].copy_from_slice(&gr.x[x][first..first + m]); }
        fitted_select(ctx, m, p.as_ptr(), 1e-11, keep.as_mut_ptr());
        let shells: Vec<u32> = (0..keep.len()).filter(|&i| keep[i] != 0).map(|i| i as u32).collect();
        let rows: Vec<u32> = shells.iter().flat_map(|&i| { let s = &ctx.shells[i as usize]; (s.ao..s.ao + 2 * s.l + 1).map(|a| a as u32) }).collect();
        let mut b = Block { first, n: m, shells, rows, ao: Vec::new() };
        if held >= 0 { let mut ao = vec![0.0; [1, 4][held as usize] * b.rows.len() * BLOCK]; fill(ctx, m, [gr.x[0].as_ptr().add(first), gr.x[1].as_ptr().add(first), gr.x[2].as_ptr().add(first)], held as usize, &b.shells, b.rows.len(), BLOCK, ao.as_mut_ptr()); b.ao = ao; }
        *out[k].lock().unwrap() = Some(b);
    });
    g.blocks = out.into_iter().map(|b| b.into_inner().unwrap().unwrap()).collect();
    Box::into_raw(Box::new(g))
}
#[no_mangle] pub unsafe extern "C" fn fitted_grid_close(g: *mut Grid) { drop(Box::from_raw(g)); }
/// rho[spin][variable][point] from orbitals scaled with the square root of their occupation. nv: 1 LDA, 4 GGA, 5 meta-GGA.
#[no_mangle] pub unsafe extern "C" fn fitted_density(g: *const Grid, nv: usize, ns: usize, c: *const *const f64, o: *const usize, rho: *mut f64) {
    let g = &*g; let (comps, out) = (nv.min(4), rho as usize);
    let cs: Vec<(usize, usize)> = (0..ns).map(|s| (*c.add(s) as usize, *o.add(s))).collect();
    let deriv = (comps > 1) as usize;
    parallel(g.ctx().threads, g.blocks.len(), Work::new, |w, k| {
        let b = &g.blocks[k];
        let Work { ao: buf, psi, .. } = w;
        let ao = if b.ao.is_empty() { g.fresh(b, deriv, buf) } else { &b.ao[..] };
        for (s, &(c, o)) in cs.iter().enumerate() {
            Grid::orbitals(b, ao, c as *const f64, o, comps, psi);
            let r = (out as *mut f64).add(s * nv * g.n + b.first);
            let mut t = [[0.0f64; BLOCK]; 5];
            for i in 0..o { let p = |q: usize| psi.as_ptr().add((q * o + i) * BLOCK);
                let mut z = 0;
                while z < BLOCK {
                    let a = V::load(p(0).add(z));
                    let add = |t: &mut [f64; BLOCK], v: V| { let q = t.as_mut_ptr().add(z); (V::load(q) + v).store(q) };
                    add(&mut t[0], a * a);
                    for q in 1..comps { let d = V::load(p(q).add(z)); add(&mut t[q], (a + a) * d); if nv > 4 { add(&mut t[4], (d * d).scale(0.5)); } }
                    z += N;
                }
            }
            for q in 0..nv { std::ptr::copy_nonoverlapping(t[q].as_ptr(), r.add(q * g.n), b.n); }
        }
    });
}
impl Grid { unsafe fn fresh<'a>(&self, b: &Block, deriv: usize, buf: &'a mut Vec<f64>) -> &'a [f64] {
    let need = [1, 4, 10][deriv] * b.rows.len() * BLOCK;
    room(buf, need);
    if b.n < BLOCK { buf[..need].fill(0.0); }
    fill(self.ctx(), b.n, [self.x[0].as_ptr().add(b.first), self.x[1].as_ptr().add(b.first), self.x[2].as_ptr().add(b.first)], deriv, &b.shells, b.rows.len(), BLOCK, buf.as_mut_ptr());
    &buf[..need]
} }
/// v[spin][n][n] from weighted functional derivatives u[spin][variable][point].
#[no_mangle] pub unsafe extern "C" fn fitted_potential(g: *const Grid, nv: usize, ns: usize, u: *const f64, v: *mut f64) {
    let g = &*g; let (n, comps, u) = (g.ctx().nao, nv.min(4), u as usize);
    let done = parallel(g.ctx().threads, g.blocks.len(), || { let mut w = Work::new(); w.v = vec![0.0; ns * n * n]; w }, |w, q| {
        let b = &g.blocks[q]; let k = b.rows.len();
        let Work { ao: buf, b: t, v, .. } = w;
        let ao = if b.ao.is_empty() { g.fresh(b, (comps > 1) as usize, buf) } else { &b.ao[..] };
        for s in 0..ns {
            let mut f = [[0.0f64; BLOCK]; 5];
            for x in 0..nv { std::ptr::copy_nonoverlapping((u as *const f64).add((s * nv + x) * g.n + b.first), f[x].as_mut_ptr(), b.n); }
            let parts = if nv > 4 { 4 } else { 1 };
            room(t, parts * k * BLOCK);
            for m in 0..k { let mut z = 0; while z < BLOCK {
                let a = |x: usize| V::load(ao.as_ptr().add((x * k + m) * BLOCK + z));
                let mut r = a(0) * V::load(f[0].as_ptr().add(z)).scale(0.5);
                for x in 1..comps { r = r.fma(a(x), V::load(f[x].as_ptr().add(z))); }
                r.store(t.as_mut_ptr().add(m * BLOCK + z));
                if nv > 4 { let w = V::load(f[4].as_ptr().add(z)).scale(0.25); for x in 1..4 { (a(x) * w).store(t.as_mut_ptr().add((x * k + m) * BLOCK + z)); } }
                z += N;
            } }
            let v = v.as_mut_ptr().add(s * n * n);
            for x in 0..parts {
                products(ao.as_ptr().add(x * k * BLOCK), t.as_ptr().add(x * k * BLOCK), k, |m, j, z| *v.add(*b.rows.get_unchecked(m) as usize * n + *b.rows.get_unchecked(j) as usize) += z);
            }
        }
    });
    let v = std::slice::from_raw_parts_mut(v, ns * n * n); v.fill(0.0);
    for w in done { for (a, b) in v.iter_mut().zip(&w.v) { *a += b; } }
    for s in 0..ns { let m = &mut v[s * n * n..(s + 1) * n * n]; for i in 0..n { for j in 0..=i { let x = m[i * n + j] + m[j * n + i]; m[i * n + j] = x; m[j * n + i] = x; } } }
}
/// Nuclear derivative of the integral with fixed weights, the points moving with their atom home[point].
#[no_mangle] pub unsafe extern "C" fn fitted_force(g: *const Grid, nv: usize, ns: usize, c: *const *const f64, o: *const usize, u: *const f64, home: *const u32, out: *mut f64) {
    let g = &*g; let (comps, u, home, na) = (nv.min(4), u as usize, home as usize, g.ctx().natm);
    let cs: Vec<(usize, usize)> = (0..ns).map(|s| (*c.add(s) as usize, *o.add(s))).collect();
    let atom: Vec<usize> = { let mut a = vec![0; g.ctx().nao]; for s in &g.ctx().shells { for m in 0..2 * s.l + 1 { a[s.ao + m] = s.center; } } a };
    const SEC: [[usize; 3]; 3] = [[4, 5, 6], [5, 7, 8], [6, 8, 9]];
    let done = parallel(g.ctx().threads, g.blocks.len(), || { let mut w = Work::new(); w.g = vec![0.0; 3 * na]; w }, |w, q| {
        let b = &g.blocks[q]; let k = b.rows.len();
        let Work { ao: buf, psi, b: t, h, g: acc, .. } = w;
        let ao = g.fresh(b, if comps > 1 { 2 } else { 1 }, buf);
        let mut whole = [[0.0f64; BLOCK]; 3];
        for (s, &(c, o)) in cs.iter().enumerate() {
            let c = c as *const f64;
            Grid::orbitals(b, ao, c, o, comps, psi);
            let mut f = [[0.0f64; BLOCK]; 5];
            for x in 0..nv { std::ptr::copy_nonoverlapping((u as *const f64).add((s * nv + x) * g.n + b.first), f[x].as_mut_ptr(), b.n); }
            room(t, o * BLOCK);
            for y in 0..comps {
                // y = 0: sum_c psi_c u_c, otherwise psi_0 u_y + tau part
                for i in 0..o { let mut z = 0; while z < BLOCK {
                    let p = |q: usize| V::load(psi.as_ptr().add((q * o + i) * BLOCK + z)); let w = |q: usize| V::load(f[q].as_ptr().add(z));
                    let mut r = p(0) * w(y);
                    if y == 0 { for q in 1..comps { r = r.fma(p(q), w(q)); } } else if nv > 4 { r = r.fma(p(y), w(4).scale(0.5)); }
                    r.store(t.as_mut_ptr().add(i * BLOCK + z)); z += N;
                } }
                zeros(h, k * BLOCK);
                combine(h.as_mut_ptr(), k, t.as_ptr(), o, |i, m| *c.add(b.rows[m] as usize * o + i));
                for x in 0..3 {
                    let comp = if y == 0 { 1 + x } else { SEC[x][y - 1] };
                    for m in 0..k {
                        let (p, r) = (ao.as_ptr().add((comp * k + m) * BLOCK), h.as_ptr().add(m * BLOCK));
                        let mut a = V::zero(); let mut z = 0;
                        while z < BLOCK { let v = V::load(p.add(z)) * V::load(r.add(z)); a += v; let e = whole[x].as_mut_ptr().add(z); (V::load(e) + v).store(e); z += N; }
                        acc[3 * atom[b.rows[m] as usize] + x] -= 2.0 * a.sum();
                    }
                }
            }
        }
        for z in 0..b.n { let a = *(home as *const u32).add(b.first + z) as usize; for x in 0..3 { acc[3 * a + x] += 2.0 * whole[x][z]; } }
    });
    let out = std::slice::from_raw_parts_mut(out, 3 * na); out.fill(0.0);
    for w in done { for (a, b) in out.iter_mut().zip(&w.g) { *a += b; } }
}
/// Becke weights of all points (energy null) or the nuclear derivative of sum energy ln(weight). home sorted into runs.
#[no_mangle] pub unsafe extern "C" fn fitted_partition(natm: usize, xyz: *const f64, far: *const f64, shift: *const f64, n: usize, r: *const f64, home: *const u32, energy: *const f64, threads: usize, out: *mut f64) {
    let h = std::slice::from_raw_parts(home, n);
    let mut runs = Vec::new(); let mut s = 0;
    while s < n { let mut e = s + 1; while e < n && h[e] == h[s] && e - s < 1024 { e += 1; } runs.push((s, e)); s = e; }
    let (xyz, far, shift, r, energy, o) = (xyz as usize, far as usize, shift as usize, r as usize, energy as usize, out as usize);
    let done = parallel(threads, runs.len(), || vec![0.0; 3 * natm], |acc, k| {
        let (s, e) = runs[k]; let m = e - s;
        let mut p = vec![0.0; 3 * m];
        for q in 0..m { for x in 0..3 { p[x * m + q] = *(r as *const f64).add(3 * (s + q) + x); } }
        let go = |en: *const f64, out: *mut f64| fitted_cells(natm, xyz as *const f64, far as *const f64, shift as *const f64, h[s] as usize, m, p.as_ptr(), en, out);
        if energy == 0 { go(std::ptr::null(), (o as *mut f64).add(s)); }
        else { let mut f = vec![0.0; 3 * natm]; go((energy as *const f64).add(s), f.as_mut_ptr()); for (a, b) in acc.iter_mut().zip(&f) { *a += b; } }
    });
    if energy != 0 { let out = std::slice::from_raw_parts_mut(out, 3 * natm); out.fill(0.0); for a in done { for (x, y) in out.iter_mut().zip(&a) { *x += y; } } }
}
