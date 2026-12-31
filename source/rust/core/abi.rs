// C ABI shared by the JavaScript and Python bindings. A handle owns the molecule, its integrals and its grids.
// shell[6 ns] = centre, primitives, first exponent, functions, first function, species (0 electrons, 1.. quantum nuclei)
// func[4 nf]  = AO index, l, m, first coefficient (one per primitive, radial normalisation included). Electrons come first.
#[repr(C)] pub struct Mol { ncen: usize, nat: usize, nshell: usize, nao: usize, xyz: *const f64, q: *const f64, shell: *const i32, func: *const i32, exps: *const f64, coef: *const f64, threads: usize, cut: f64, prim: f64 }
pub struct Handle { c: Ctx, nat: usize, f: Option<Fields<'static>>, grids: Vec<(usize, Grid)> }
unsafe fn sl<'a>(p: *const f64, n: usize) -> &'a [f64] { core::slice::from_raw_parts(p, n) }
unsafe fn sm<'a>(p: *mut f64, n: usize) -> &'a mut [f64] { core::slice::from_raw_parts_mut(p, n) }
unsafe fn context(m: &Mol) -> Ctx {
    let x = (0..m.ncen).map(|i| [*m.xyz.add(3 * i), *m.xyz.add(3 * i + 1), *m.xyz.add(3 * i + 2)]).collect();
    let sh = (0..m.nshell).map(|i| { let g = |k: usize| *m.shell.add(6 * i + k) as usize;
        let f = (0..g(3)).map(|j| { let r = |k: usize| *m.func.add(4 * (g(4) + j) + k) as usize;
            Fun { ao: r(0), l: r(1), m: r(2), c: sl(m.coef.add(r(3)), g(1)).to_vec(), t: harmonics(r(1), r(2)) } }).collect();
        Shell::new(g(0), g(5), sl(m.exps.add(g(2)), g(1)).to_vec(), f) }).collect();
    Ctx::new(sh, x, sl(m.q, m.ncen).to_vec(), m.nao, m.cut, m.prim, m.threads)
}
fn nuclear(c: &Ctx, nat: usize, g: &mut [f64]) -> f64 {
    let mut nuc = 0.0;
    for i in 0..c.xyz.len() { for j in 0..i.min(nat) {
        let d = [0, 1, 2].map(|k| c.xyz[i][k] - c.xyz[j][k]);
        let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        let e = c.q[i] * c.q[j] / r2.sqrt();
        nuc += e;
        for k in 0..3 { g[3 * i + k] -= e / r2 * d[k]; g[3 * j + k] += e / r2 * d[k]; }
    } }
    nuc
}
#[no_mangle] pub extern "C" fn core_alloc(bytes: usize) -> *mut u8 { let mut v: Vec<u64> = Vec::new(); if v.try_reserve_exact(bytes / 8 + 1).is_err() { return core::ptr::null_mut(); } let p = v.as_mut_ptr(); core::mem::forget(v); p as *mut u8 }
#[no_mangle] pub unsafe extern "C" fn core_release(p: *mut u8, bytes: usize) { drop(Vec::from_raw_parts(p as *mut u64, 0, bytes / 8 + 1)); }
#[no_mangle] pub unsafe extern "C" fn core_open(m: *const Mol) -> *mut Handle {
    let h = Box::into_raw(Box::new(Handle { c: context(&*m), nat: (*m).nat, f: None, grids: Vec::new() }));
    (*h).f = Some(Fields::new(&*(&(*h).c as *const Ctx), Store::Packed)); // the context lives as long as the handle
    h
}
#[no_mangle] pub unsafe extern "C" fn core_close(h: *mut Handle) { (*h).f = None; drop(Box::from_raw(h)); }
// Replace stored integrals: tol > 0 Cholesky vectors (returns their number), tol < 0 no storage, 0 packed maps.
#[no_mangle] pub unsafe extern "C" fn core_store(h: *mut Handle, tol: f64) -> isize {
    let c = &*(&(*h).c as *const Ctx);
    let (s, r) = if tol > 0.0 { match c.cholesky(tol, 14 * c.nao) { Some((r, b)) => (Store::Vectors(r, b), r as isize), None => return -1 } } else if tol < 0.0 { (Store::Direct, 0) } else { (Store::Packed, 0) };
    (*h).f = Some(Fields::new(c, s));
    r
}
#[no_mangle] pub unsafe extern "C" fn core_stored(h: *const Handle) -> usize { (*h).f.as_ref().unwrap().stored() * 8 }
#[no_mangle] pub unsafe extern "C" fn core_pairs(h: *const Handle) -> usize { (*h).c.np }
#[no_mangle] pub unsafe extern "C" fn core_eri(h: *const Handle, out: *mut f64) -> usize { (*h).c.eri(sm(out, tri((*h).c.np))) }
// S, T, V (attraction of a unit negative charge), x, y, z
#[no_mangle] pub unsafe extern "C" fn core_one(h: *const Handle, out: *mut f64) { let c = &(*h).c; let n = c.nao * c.nao; c.one(sm(out, n), sm(out.add(n), n), sm(out.add(2 * n), n), sm(out.add(3 * n), 3 * n)); }
// J and K of nd arbitrary matrices. flags: 1 symmetric, 2 exchange wanted
#[no_mangle] pub unsafe extern "C" fn core_jk(h: *const Handle, nd: usize, d: *const f64, flags: u32, j: *mut f64, k: *mut f64) {
    let (f, n) = ((*h).f.as_ref().unwrap(), (*h).c.nao * (*h).c.nao);
    let ds: Vec<Vec<f64>> = (0..nd).map(|i| sl(d.add(i * n), n).to_vec()).collect();
    let (a, b) = f.jk(&ds, flags & 1 != 0, flags & 2 != 0);
    for i in 0..nd { sm(j.add(i * n), n).copy_from_slice(&a[i]); if flags & 2 != 0 { sm(k.add(i * n), n).copy_from_slice(&b[i]); } }
}
// (pq|rs) for four coefficient blocks (rows = orbitals)
#[no_mangle] pub unsafe extern "C" fn core_transform(h: *const Handle, n: *const usize, c: *const f64, out: *mut f64) {
    let (x, f) = (&(*h).c, (*h).f.as_ref().unwrap());
    let m: Vec<usize> = (0..4).map(|i| *n.add(i)).collect();
    let mut at = 0;
    let b: Vec<&[f64]> = m.iter().map(|k| { let s = sl(c.add(at), k * x.nao); at += k * x.nao; s }).collect();
    let o = x.full(&x.half(&f.map(Map::Coulomb), b[2], b[3]), b[0], b[1]);
    sm(out, o.len()).copy_from_slice(&o);
}
// Derivatives of any one- and two-particle density. js, ks: count, then weights, then matrices.
#[no_mangle] pub unsafe extern "C" fn core_gradient(h: *const Handle, pt: *const f64, pv: *const f64, w: *const f64, nj: usize, wj: *const f64, xj: *const f64, nk: usize, wk: *const f64, xk: *const f64, ns: *const f64, tol: f64, g: *mut f64) {
    let c = &(*h).c;
    let n = c.nao * c.nao;
    let g = sm(g, 3 * c.xyz.len());
    c.grad1(sl(pt, n), sl(pv, n), sl(w, n), g);
    let a: Vec<(&[f64], f64)> = (0..nj).map(|i| (sl(xj.add(i * n), n), *wj.add(i))).collect();
    let b: Vec<(&[f64], f64)> = (0..nk).map(|i| (sl(xk.add(i * n), n), *wk.add(i))).collect();
    c.grad2(&a, &b, if ns.is_null() { None } else { Some(sl(ns, tri(c.np))) }, tol, g);
}
#[no_mangle] pub unsafe extern "C" fn core_nuclear(h: *const Handle, g: *mut f64) -> f64 { let c = &(*h).c; nuclear(c, (*h).nat, sm(g, 3 * c.xyz.len())) }
fn numbers(h: &Handle) -> Vec<usize> { h.c.q[..h.nat].iter().map(|z| *z as usize).collect() }
unsafe fn grid(h: *mut Handle, level: usize) -> usize { let h = &mut *h; if let Some(i) = h.grids.iter().position(|g| g.0 == level) { return i; } let z = numbers(h); let g = Grid::new(&z, &h.c.xyz[..h.nat], level, h.c.threads); h.grids.push((level, g)); h.grids.len() - 1 }
// Exchange-correlation energy and electron count; potential added to v
#[no_mangle] pub unsafe extern "C" fn core_xc(h: *mut Handle, level: usize, mix: *const f64, d: *const f64, v: *mut f64, out: *mut f64) {
    let i = grid(h, level);
    let n = (*h).c.nao * (*h).c.nao;
    let r = (*h).c.vxc(&(&(*h).grids)[i].1, &core::array::from_fn(|k| *mix.add(k)), &Rho::Matrix(sl(d, n)), sm(v, n));
    *out = r.0; *out.add(1) = r.1;
}
#[no_mangle] pub unsafe extern "C" fn core_eigh(n: usize, a: *mut f64, w: *mut f64) -> i32 { let m = sm(a, n * n); match eigh(m, n) { Some((e, v)) => { m.copy_from_slice(&v); sm(w, n).copy_from_slice(&e); 0 } None => 1 } }
// Density of a small basis carried to the handle's basis through S^-1 <target|small>
#[no_mangle] pub unsafe extern "C" fn core_project(target: *const Mol, small: *const Mol, dm: *const f64, out: *mut f64) {
    let (a, b) = (&*target, &*small);
    let (n, m) = (a.nao, b.nao);
    let (mut ca, cb) = (context(a), context(b));
    let mut sh = core::mem::take(&mut ca.shells);
    for s in cb.shells { let f = s.f.into_iter().map(|f| Fun { ao: f.ao + n, ..f }).collect(); sh.push(Shell::new(s.center, s.species, s.e, f)); }
    let c = Ctx::new(sh, ca.xyz.clone(), vec![0.0; ca.q.len()], n + m, 1e-14, 1e-14, 1);
    let t = n + m;
    let (mut s, mut x, mut y, mut z) = (vec![0.0; t * t], vec![0.0; t * t], vec![0.0; t * t], vec![0.0; 3 * t * t]);
    c.one(&mut s, &mut x, &mut y, &mut z);
    let sa: Vec<f64> = (0..n * n).map(|k| s[k / n * t + k % n]).collect();
    let p: Vec<f64> = (0..n * m).map(|k| s[k / m * t + n + k % m]).collect();
    let (w, u) = eigh(&sa, n).unwrap();
    let mut inv = vec![0.0; n * n];
    for k in 0..n { if w[k] > 1e-8 { for i in 0..n { add_to(u[k * n + i] / w[k], &u[k * n..(k + 1) * n], &mut inv[i * n..(i + 1) * n]); } } }
    let q = mul(&inv, &p, n, n, m, false);
    let qd = mul(&q, sl(dm, m * m), n, m, m, false);
    for i in 0..n { for j in 0..n { *out.add(i * n + j) = ip(&qd[i * m..(i + 1) * m], &q[j * m..(j + 1) * m]); } }
}
// Complete calculations.
// opts: 0 commutator tolerance, 1 energy tolerance, 2 cycles, 3 gradient wanted, 4 guess kind (0 density, 1 orbitals), 5 gradient cutoff,
//       6 grid level (-1 none), 7 starting grid (-1 none), 8..15 functional weights, 16 17 opposite and same-spin MP2 scales,
//       18 CIS roots, 19 triplet, 20 state whose gradient is wanted (0 ground state)
// out:  energy, cycles, error, exact-field checks, gradient[3 ncen], per spin D C eps, S T V x y z,
//       reference energy, opposite- and same-spin correlation, relaxed electronic dipole[3], stored bytes, then per root: energy, dipole[3]
#[no_mangle] pub unsafe extern "C" fn core_run(h: *mut Handle, nspin: usize, na: usize, nb: usize, guess: *const f64, opts: *const f64, out: *mut f64) -> i32 {
    let o = |k: usize| *opts.add(k);
    let (c, f) = (&(*h).c, (*h).f.as_ref().unwrap());
    let nn = c.nao * c.nao;
    let level = |k: usize| if o(k) < 0.0 { None } else { Some(o(k) as usize) };
    let plan = Plan { occ: if nspin == 1 { vec![na] } else { vec![na, nb] }, mix: core::array::from_fn(|k| if o(6) >= 0.0 { o(8 + k) } else { (k == 0) as usize as f64 }), level: level(6), coarse: level(7), conv: o(0), etol: o(1), maxit: o(2) as usize };
    let gs = (0..nspin).map(|k| sl(guess.add(k * nn), nn).to_vec()).collect();
    let mut g = vec![0.0; 3 * c.xyz.len()];
    let nuc = nuclear(c, (*h).nat, &mut g);
    let r = match mean_field(c, f, (*h).nat, &plan, if o(4) == 1.0 { Guess::Orbitals(gs) } else { Guess::Density(gs) }, nuc) { Some(r) => r, None => return 1 };
    let mut extra = vec![r.scf.energy, 0.0, 0.0, 0.0, 0.0, 0.0, f.stored() as f64 * 8.0];
    let mut energy = r.scf.energy;
    let want = o(3) == 1.0;
    if nspin == 1 && (o(16) != 0.0 || o(17) != 0.0) && na < c.nao {
        let x = match mp2(c, f, &r, o(16), o(17)) { Some(x) => x, None => return 2 };
        energy += o(16) * x.os + o(17) * x.ss;
        extra[1] = x.os; extra[2] = x.ss;
        for a in 0..3 { extra[3 + a] = ip(&r.one[(3 + a) * nn..(4 + a) * nn], &r.scf.d[0]) + ip(&r.one[(3 + a) * nn..(4 + a) * nn], &x.p); }
        if want { x.gradient(c, &r.scf.d[0], o(5), &mut g); }
    } else if nspin == 1 && o(18) > 0.0 && na < c.nao {
        let x = match cis(c, f, &r, o(18) as usize, o(19) == 1.0, 1e-7) { Some(x) => x, None => return 3 };
        for k in 0..x.w.len() { extra.push(x.w[k]); extra.extend(x.dipole[k]); }
        let s = o(20) as usize;
        if s > x.w.len() { return 3; }
        if s > 0 { energy += x.w[s - 1]; if want && x.gradient(s - 1, c, f, &r, o(5), &mut g).is_none() { return 2; } } else if want { r.gradient(c, o(5), &mut g); }
    } else if want { r.gradient(c, o(5), &mut g); }
    let mut k = 0;
    let mut put = |x: &[f64]| { sm(out.add(k), x.len()).copy_from_slice(x); k += x.len(); };
    put(&[energy, r.scf.cycles as f64, r.scf.error, r.scf.checks as f64]);
    put(&g);
    for s in 0..nspin { put(&r.scf.d[s]); put(&r.scf.c[s]); put(&r.scf.e[s]); }
    put(&r.one); put(&extra);
    0
}
// Electrons (pairs) with quantum nuclei of the given masses. guess: electronic density.
// out: energy, cycles, error, 0, gradient[3 ncen], then per species: D, C, eps
#[no_mangle] pub unsafe extern "C" fn core_neo(h: *mut Handle, pairs: usize, nq: usize, mass: *const f64, guess: *const f64, conv: f64, maxit: usize, want: i32, tol: f64, out: *mut f64) -> i32 {
    let (c, f) = (&(*h).c, (*h).f.as_ref().unwrap());
    let ne = c.electrons();
    let m = sl(mass, nq);
    let mut g = vec![0.0; 3 * c.xyz.len()];
    let nuc = nuclear(c, (*h).nat, &mut g);
    let r = match neo(c, f, pairs, m, sl(guess, ne * ne), nuc, conv, maxit) { Some(r) => r, None => return 1 };
    if want != 0 { r.gradient(c, m, tol, &mut g); }
    let mut k = 0;
    let mut put = |x: &[f64]| { sm(out.add(k), x.len()).copy_from_slice(x); k += x.len(); };
    put(&[r.scf.energy, r.scf.cycles as f64, r.scf.error, 0.0]);
    put(&g);
    for s in 0..=nq { put(&r.scf.d[s]); put(&r.scf.c[s]); put(&r.scf.e[s]); }
    0
}
