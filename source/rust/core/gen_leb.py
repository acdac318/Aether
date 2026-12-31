"""Octahedral representatives (x>=y>=z>=0) of the Lebedev rules used by PySCF grid levels 0-4, plus radii tables."""
import numpy as np
from pyscf.dft import LebedevGrid, radi, gen_grid
from pyscf.data import radii
need = [50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590]
out = ["// Generated from PySCF 2.15.1: Lebedev rules as octahedral representatives (x, y, z, weight), Bragg radii, Treutler xi."]
tot = 0
for n in need:
    g = LebedevGrid.MakeAngularGrid(n)
    rep = {}
    for x, y, z, w in g:
        k = tuple(sorted(np.round(np.abs([x, y, z]), 12), reverse=True))
        rep.setdefault(k, (sorted(np.abs([x, y, z]), reverse=True), w, 0))
    rows = [(*v[0], v[1]) for v in rep.values()]
    # regenerate and compare
    pts = set()
    import itertools
    for x, y, z, w in rows:
        for p in set(itertools.permutations((x, y, z))):
            for s in itertools.product((1, -1), repeat=3):
                pts.add((round(p[0]*s[0], 12)+0., round(p[1]*s[1], 12)+0., round(p[2]*s[2], 12)+0.))
    assert len(pts) == n, (n, len(pts))
    tot += len(rows)
    out.append("static LEB%d: [[f64; 4]; %d] = [%s];" % (n, len(rows), ", ".join("[%s]" % ", ".join(repr(float(v)) for v in r) for r in rows)))
out.append("fn lebedev(n: usize) -> &'static [[f64; 4]] { match n { %s, _ => panic!(\"angular grid\") } }" % ", ".join("%d => &LEB%d" % (n, n) for n in need))
out.append("static BRAGG: [f64; 37] = [%s];" % ", ".join(repr(float(v)) for v in radii.BRAGG[:37]))
out.append("static XI: [f64; 37] = [%s];" % ", ".join(repr(float(v)) for v in radi._treutler_ahlrichs_xi[:37]))
open("leb.rs", "w").write("\n".join(out)+"\n")
print(tot, "orbits", len("\n".join(out)))
