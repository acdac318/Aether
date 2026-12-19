"""Preserve original LDA operator bytes and field energy across XC tile boundaries."""
from pathlib import Path
import runpy
import numpy as np
from pyscf.dft import libxc
evaluate = libxc.eval_xc
core = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'periodic_neo.py'))
rng = np.random.default_rng(952)
for n in (33,131072,131073,393271):
    rho=rng.random(n)**8
    rho[:3]=[0.,1e-16,1e-9]
    v=rng.normal(size=n)
    exc,vxc=evaluate('lda,vwn',rho,spin=0,deriv=1)[:2]
    pot,energy=core['_gamma_xc'](rho,v.copy(),evaluate)
    assert np.array_equal(v+vxc[0],pot)
    assert np.dot(.5*v+exc,rho)==energy
print("LDA/VWN grid operator and field energy match")
