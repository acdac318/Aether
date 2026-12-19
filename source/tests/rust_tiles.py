"""Exercise full and screened operators, including worker-local range lists."""
import json
import os
from pathlib import Path
import runpy

for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'

import numpy as np
from pyscf.pbc import gto

root=Path(__file__).resolve().parents[1]
tiled=runpy.run_path(str(root/'bridge/separable_ao.py'))
fields=runpy.run_path(str(root/'bridge/gamma_fields.py'))
fn=fields['kernel']().axial
library=os.environ['AETHER_RUST_LIBRARY']
rng=np.random.default_rng(951)

for case,grid in [('ice',(247,)*3),('lih',(81,)*3)]:
    job=json.loads(Path(__file__).with_name('rust-'+case+'.json').read_bytes())
    b=job['bands']
    cell=gto.Cell(atom=[(a['el'],tuple(a[k] for k in 'xyz')) for a in b['atoms']],
                  a=b['cell'],basis=b['basis'],pseudo='gth-pade',precision=b['precision'],
                  unit='Angstrom',verbose=0).build()
    raw=tiled['Blocks'](cell,grid,lambda:None,slice(0,int(np.prod(grid))))
    ax=tiled['axial_plan'](raw,fn)
    # Plan with the whole cell so the primitive-range path is active.
    # Then exercise just nine planes with deterministic signed weights.
    raw.x=raw.x[:9]
    raw.stop=9*grid[1]*grid[2]
    n=raw.nb
    c=rng.normal(size=(n,13))
    v=rng.normal(size=raw.stop)
    for screen in ([True,False] if case=='ice' else [False]):
        ax.screen=screen
        if screen: assert ax.ranges is not None
        os.environ.pop('AETHER_RUST_LIBRARY',None)
        ref=ax._adjoint_density(c),ax.potential(v)
        os.environ['AETHER_RUST_LIBRARY']=library
        for workers in (1,4,4):
            os.environ['AETHER_RUST_THREADS']=str(workers)
            before=getattr(ax,'rust_calls',0)
            rho,mat=ax._adjoint_density(c),ax.potential(v)
            assert ax.rust_calls==before+2
            assert rho.tobytes()==ref[0].tobytes() and mat.tobytes()==ref[1].tobytes()
        print(case,ax.inv.shape,screen,'bitwise match',flush=True)
