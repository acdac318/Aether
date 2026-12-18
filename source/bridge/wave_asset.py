"""Local Aether SCF archives. Numeric arrays only; never unpickle a molecule or a solver."""
import hashlib
import hmac
import io
import json
import os
from pathlib import Path
import sys
import tempfile

MIB = 1024**2
FORMAT = "aether.wave.v1"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def encode(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":"))


def atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
    os.replace(tmp.name, path)


def environment():
    import numpy, pyscf, h5py, scipy
    return dict(python=sys.version, numpy=numpy.__version__, scipy=scipy.__version__,
                pyscf=pyscf.__version__, h5py=h5py.__version__)


def open_verified(file, sha):
    import h5py
    check(not file.is_symlink() and file.is_file() and 0 < file.stat().st_size <= 256*MIB, "Invalid wave archive")
    data = file.read_bytes()
    check(hashlib.sha256(data).hexdigest() == sha, "Wave archive SHA-256 mismatch")
    return h5py.File(io.BytesIO(data), "r")


def basis_info(m):
    return encode(dict(labels=[m.atom_symbol(i) for i in range(m.natm)], basis=m._basis, ecp=m._ecp,
                       charge=m.charge, spin=m.spin, cart=m.cart))


def projected(h, target):
    """Project occupied orbitals by cross overlap and reorthogonalize in target metric."""
    import numpy as np
    from pyscf import gto
    info = json.loads(h.attrs["basis"])
    check(not info["ecp"] and not target._ecp and not target.cart and not info["cart"], "Projection requires all-electron spherical bases")
    check(info["labels"] == [target.atom_symbol(i) for i in range(target.natm)] and
          info["charge"] == target.charge and info["spin"] == target.spin, "Projection atom, charge or spin mismatch")
    old = gto.M(atom=list(zip(info["labels"], h["coordsBohr"][:])), unit="Bohr",
                basis=info["basis"], charge=info["charge"], spin=info["spin"], verbose=0)
    s = target.intor_symmetric("int1e_ovlp")
    cross = gto.intor_cross("int1e_ovlp", target, old)
    c, occ = h["mo_coeff"][:], h["mo_occ"][:]
    def channel(mo, n):
        chosen = n > 1e-8
        if not np.any(chosen):
            return np.zeros_like(s)
        b = np.linalg.solve(s, cross @ mo[:,chosen])
        e, v = np.linalg.eigh(b.T @ s @ b)
        check(e.min() > 1e-5, "Occupied space lost rank during projection")
        b = b @ ((v / np.sqrt(e)) @ v.T)
        return (b * n[chosen]) @ b.T
    return channel(c, occ) if c.ndim == 2 else np.array([channel(a,b) for a,b in zip(c,occ)])


class Asset:
    def __init__(self, spec):
        self.config = spec.pop("_assets")
        self.spec = spec
        self.pending = bool(self.config.get("sha256"))
        self.extended = self.config["mode"] == "all"
        self.limit = min(192 if self.extended else 48, spec["memoryMB"]//8)*MIB
        self.file = Path("wave.h5")
        self.info = None

    def room(self, nbytes):
        return self.extended and self.info is not None and 0 <= nbytes <= self.limit-self.file.stat().st_size

    def commit(self, tmp, meta):
        check(tmp.stat().st_size <= 256*MIB, "Asset file too large")
        meta["sha256"] = hashlib.sha256(tmp.read_bytes()).hexdigest()
        meta["bytes"] = tmp.stat().st_size
        body = encode(meta)
        signature = hmac.new(bytes.fromhex(self.config["key"]), body.encode("ascii"), "sha256").hexdigest()
        os.replace(tmp, self.file)
        atomic(Path("wave-index.json"), encode(dict(body=body, signature=signature)).encode())
        self.info = meta

    def save(self, mf, step, gradient=None):
        import numpy as np
        import h5py
        try:
            m = mf.mol
            n = m.nao_nr()
            if n*n*8*10 > self.limit or not mf.converged:
                return
            dm = mf.make_rdm1()
            arrays = dict(mo_coeff=mf.mo_coeff, mo_energy=mf.mo_energy, mo_occ=mf.mo_occ, density=dm,
                          overlap=mf.get_ovlp(), fock=mf.get_fock(dm=dm), coordsBohr=m.atom_coords())
            if gradient is not None:
                arrays["gradient"] = np.asarray(gradient).reshape(-1,3)
            if self.extended:
                eri = getattr(mf, "_eri", None)
                count = n*(n+1)//2
                if (isinstance(eri,np.ndarray) and eri.shape==(count*(count+1)//2,) and
                        eri.nbytes+n*n*8*10 <= self.limit):
                    arrays["eri_s8"] = eri
            meta = dict(format=FORMAT, kind="hdf5", arrays=list(arrays), step=step, nao=n, energy=float(mf.e_tot),
                        atoms=[dict(el=m.atom_pure_symbol(i), x=float(r[0]), y=float(r[1]), z=float(r[2]))
                               for i,r in enumerate(m.atom_coords(unit="Angstrom"))])
            tmp = Path("wave.next")
            with h5py.File(tmp, "w") as h:
                h.attrs.update(format=FORMAT, versions=encode(environment()), basis=basis_info(m),
                               spec=encode(self.spec), ao_labels=encode(m.ao_labels()), step=step, energy=float(mf.e_tot),
                               units="atomic units: Ha, bohr, gradient Ha/bohr", reference=type(mf).__name__)
                for k,a in arrays.items():
                    arr = np.asarray(a)
                    check(arr.dtype.kind in "ifc" and np.isfinite(arr).all(), "Invalid array")
                    h.create_dataset(k, data=arr)
            self.commit(tmp, meta)
        except Exception as error:
            print("AETHER_ASSET_SKIPPED", type(error).__name__, str(error)[:160], file=sys.stderr, flush=True)

    def extra(self, arrays):
        if not self.extended or self.info is None:
            return
        import h5py, numpy as np, shutil, re
        tmp = Path("wave.next")
        try:
            shutil.copyfile(self.file,tmp)
            names = []
            with h5py.File(tmp, "r+") as h:
                def put(k,a):
                    if isinstance(a,(list,tuple)):
                        for i,x in enumerate(a):
                            put(k+"/"+str(i),x)
                    elif (isinstance(a,np.ndarray) and a.dtype.kind in "ifc" and
                          re.fullmatch(r"[A-Za-z0-9_]+(?:/[A-Za-z0-9_]+)*",k) and k not in h and
                          h.id.get_filesize()+a.nbytes <= self.limit and np.isfinite(a).all()):
                        h.create_dataset(k,data=a)
                        names.append(k)
                for k,a in arrays.items():
                    put(k,a)
            if names:
                self.commit(tmp,dict(self.info,arrays=self.info["arrays"]+names))
            elif tmp.exists():
                tmp.unlink()
        except Exception as error:
            print("AETHER_EXTRA_SKIPPED", type(error).__name__, file=sys.stderr, flush=True)

    def restore(self, mf):
        import numpy as np
        m = mf.mol
        with open_verified(Path("previous.h5"), self.config["sha256"]) as h:
            check(h.attrs["format"] == FORMAT and h.attrs["versions"]==encode(environment()), "Wave archive version mismatch")
            check(h.attrs["reference"]==type(mf).__name__, "SCF reference mismatch")
            s = mf.get_ovlp()
            if self.config.get("project"):
                dm = projected(h,m)
                used = "projected occupied orbitals"
            else:
                check(h.attrs["basis"]==basis_info(m) and h.attrs["ao_labels"]==encode(m.ao_labels()) and
                      np.allclose(h["coordsBohr"][:],m.atom_coords(),atol=1e-11,rtol=0) and
                      np.allclose(h["overlap"][:],s,atol=1e-10,rtol=0), "Incompatible AO basis or geometry")
                dm = h["density"][:]
                used = "density"
                if "eri_s8" in h:
                    pair = m.nao_nr()*(m.nao_nr()+1)//2
                    eri = h["eri_s8"][:]
                    check(eri.shape==(pair*(pair+1)//2,) and eri.dtype.kind=="f" and np.isfinite(eri).all(),
                          "Invalid packed electron repulsion integrals")
                    mf._eri = eri
                    used += " + eri_s8"
            check(dm.shape in (s.shape,(2,)+s.shape) and dm.dtype.kind=="f" and np.isfinite(dm).all() and
                  np.allclose(dm,dm.swapaxes(-1,-2),atol=1e-9,rtol=0), "Invalid density matrix")
            counts = np.einsum("...ij,ji->...",dm,s)
            check(np.allclose(counts,m.nelec if dm.ndim==3 else m.nelectron,atol=1e-5,rtol=0), "Density electron count mismatch")
        self.pending = False
        print("AETHER_WAVE_REUSED "+used,flush=True)
        return dm


def main():
    """Inspect a trusted file or save a projected guess. Never run a new SCF."""
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["inspect","project"])
    p.add_argument("file", type=Path)
    p.add_argument("--sha256", required=True)
    p.add_argument("--trust-local", action="store_true", required=True)
    p.add_argument("--basis", choices=["sto-3g","6-31g","6-31g*","6-31g**","cc-pvdz","cc-pvtz","def2-svp","def2-tzvp"])
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.action=="project" and (not args.basis or not args.out):
        p.error("Specify --basis and a new --out file.")
    if args.action=="inspect" and (args.basis or args.out):
        p.error("Inspection takes no output or basis.")
    for k in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[k] = "1"
    with open_verified(args.file, args.sha256) as h:
        check(h.attrs["format"]==FORMAT, "Unexpected archive format")
        records = {}
        def detail(name, a):
            if hasattr(a,"shape"):
                records[name]=dict(shape=list(a.shape),dtype=str(a.dtype))
        h.visititems(detail)
        report = dict(format=FORMAT, arrays=records, step=int(h.attrs["step"]), reference=h.attrs["reference"],
                      energyHa=float(h.attrs["energy"]), versions=json.loads(h.attrs["versions"]))
        if args.action=="project":
            import numpy as np
            from pyscf import gto
            check(h.attrs["versions"]==encode(environment()),"Run in the original software environment")
            info = json.loads(h.attrs["basis"])
            check(h.attrs["reference"] in ("RHF","UHF") and len(info["labels"])<=256,"Use a small, conventional RHF/UHF file")
            target = gto.M(atom=list(zip(info["labels"],h["coordsBohr"][:])), unit="Bohr",basis=args.basis,
                           charge=info["charge"],spin=info["spin"],verbose=0)
            check(target.nao_nr()<=1500,"Projection exceeds 1500 basis functions")
            dm = projected(h,target)
            s = target.intor_symmetric("int1e_ovlp")
            n = np.einsum("...ij,ji->...",dm,s)
            check(np.allclose(n,target.nelec if dm.ndim==3 else target.nelectron,atol=1e-5,rtol=0),"Electron count mismatch")
            with args.out.open("xb") as dest:
                np.savez(dest,density=dm,overlap=s,basis=args.basis,coordsBohr=target.atom_coords(),
                         labels=info["labels"],charge=target.charge,spin=target.spin,sourceSHA256=args.sha256)
            report.update(targetBasis=args.basis,electrons=n.tolist(),converged=False)
        print(encode(report))


if __name__ == "__main__":
    main()
