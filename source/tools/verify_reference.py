"""Independent comparison of native diatomic energies against CPU PySCF."""
import json
import time
from pathlib import Path
import sys
from hashlib import sha256
import pyscf
from pyscf import lib, gto, scf, mp
lib.num_threads(1)
source = Path(__file__).resolve().parents[1]/"docs"/"reference-db.json"
data = json.loads(source.read_text(encoding="utf-8"))
results = []
start = time.perf_counter()
# RHF and MP2 use the same converged reference at each geometry.
groups = {}
for el,d,method,basis,energy,n,key in data['rows']:
    groups.setdefault((el,d,basis),[]).append((method,energy,key))
for i,((el,d,basis),items) in enumerate(groups.items()):
    if i % 50 == 0:
        print(i,len(groups),flush=True)
    try:
        mol = gto.M(atom=[(el,(0.,0.,0.)),('H',(d,0.,0.))],basis=basis,
                    unit="Angstrom",cart=False,charge=0,spin=0,verbose=0)
        mf = scf.RHF(mol)
        # The independent single-point check never reads a checkpoint.
        # Avoid writing all SCF iterates to a temporary HDF5 file.
        mf.chkfile = None
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-10
        mf.max_cycle = 100
        mf.kernel()
        if not mf.converged:
            raise RuntimeError('SCF did not converge')
        for method,energy,key in items:
            value = mf.e_tot
            if method == 'mp2':
                pt = mp.MP2(mf, frozen=0)
                value += pt.kernel(with_t2=False)[0]
            elif method != 'rhf':
                raise ValueError(method)
            results.append([key,float(value),float(energy-value)])
    except Exception as exc:
        for method,energy,key in items:
            if not results or results[-1][0]!=key:
                results.append([key,None,type(exc).__name__])
t = time.perf_counter()-start
ok = [abs(r[2]) for r in results if r[1] is not None]
summary = dict(format="aether.reference-check.v1",engine="PySCF "+pyscf.__version__,threads=1,seconds=t,
               fileSHA256=sha256(source.read_bytes()).hexdigest(),success=len(ok),
               failed=len(results)-len(ok),maxAbsoluteHa=max(ok),meanAbsoluteHa=sum(ok)/len(ok),
               above1e_6=sum(x>1e-6 for x in ok),fields=['digest','energyHa','nativeMinusPySCFHa'])
print(summary)
Path(sys.argv[1]).write_text(json.dumps(dict(**summary,rows=results),allow_nan=False,separators=(',',':'))+'\n',encoding='utf8')
