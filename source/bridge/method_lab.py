"""Aether Method Lab. Local research API. Never called by the network bridge.
Untrusted code must not be run here. A subprocess and Python -I isolate imports,
not OS permissions. Review the exact plugin first. See docs/method-lab.md.
"""
import argparse
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
import contextlib
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
import time
import types

FORMAT="aether.method-lab.v1"
ELEMENTS="H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()
BASES=("sto-3g","6-31g","6-31g**","6-31++g**","cc-pvdz","aug-cc-pvdz","def2-svp","def2-tzvp")
XC={"pbe":"PBE","pbe0":"PBE0","b3lyp":"B3LYP","lda":"LDA,VWN"}
DEFAULTS=dict(format=FORMAT,backend="auto",devices=[],cores=1,memoryMB=1024,cacheMB=64,repeat=1,
              reuse=True,maxRmsd=.3,verifyWarm=False,stability="internal",diagnostic="none",
              grid=2,convTol=1e-10,maxCycle=100,matrices=False,timeout=600)
SOURCE_SUFFIXES={".py",".c",".cc",".cpp",".cxx",".f",".f90",".f95",".rs"}
NATIVE={".so",".dylib",".dll"}


def require(ok,why):
    if not ok:
        raise ValueError(why)


def canonical(v):
    return json.dumps(v,sort_keys=True,allow_nan=False,separators=(",",":"))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def number(x,lo,hi,integer=False):
    return (type(x) is int or not integer and type(x) is float) and lo<=x<=hi


def validate_case(data):
    require(isinstance(data,dict) and not set(data)-{"name","atoms","charge","multiplicity","method","basis"},"Unknown case setting")
    c=dict(name="Molecule",charge=0,multiplicity=1,method="rhf",basis="sto-3g")
    c.update(data)
    require(isinstance(c["name"],str) and 0<len(c["name"])<=80 and c["name"].isprintable(),"Invalid case name")
    require(c["method"] in ("rhf",*XC) and c["basis"] in BASES,"Unknown method or basis")
    require(number(c["multiplicity"],1,1,True) and number(c["charge"],-64,64,True),"Restricted singlet required")
    require(isinstance(c.get("atoms"),list) and 1<=len(c["atoms"])<=64,"1–64 atoms required")
    points=[]
    n=-c["charge"]
    for a in c["atoms"]:
        require(isinstance(a,dict) and set(a)=={"el","x","y","z"} and a["el"] in ELEMENTS,"Expected H–Ar and x,y,z in Å")
        p=tuple(a[k] for k in "xyz")
        require(all(number(x,-10000,10000) for x in p) and all(math.dist(p,q)>=.15 for q in points),"Invalid coordinates")
        n+=ELEMENTS.index(a["el"])+1
        points.append(p)
    require(n>0 and n%2==0,"Closed shell requires a positive even electron count")
    return c


def validate(spec):
    require(isinstance(spec,dict) and set(spec)<=DEFAULTS.keys()|{"cases"},"Unknown method-lab field")
    p={**DEFAULTS,**spec}
    require(p["format"]==FORMAT and isinstance(p.get("cases"),list) and 1<=len(p["cases"])<=48,"Expected 1–48 cases")
    p["cases"]=[validate_case(c) for c in p["cases"]]
    for k,lo,hi in (("cores",1,64),("memoryMB",512,65536),("cacheMB",0,1024),("repeat",1,10),("maxCycle",5,1000),
                    ("convTol",1e-12,1e-7),("maxRmsd",0,2),("grid",0,6),("timeout",10,21600)):
        require(number(p[k],lo,hi,type(DEFAULTS[k]) is int),"Invalid "+k)
    require(p["cacheMB"]<=p["memoryMB"]//2,"Limit integral cache to half of target memory")
    require(all(type(p[k]) is bool for k in ("matrices","verifyWarm","reuse")),"Boolean switches required")
    require(p["backend"] in ("cpu","gpu","auto") and p["diagnostic"] in ("none","t1") and
            p["stability"] in ("none","internal","both"),"Check hardware and diagnostics")
    ids=p["devices"]
    require(isinstance(ids,list) and len(ids)<=16 and all(number(i,0,255,True) for i in ids) and
            len(set(ids))==len(ids) and (not ids or p["backend"]=="gpu"),"Use distinct devices with explicit GPU mode")
    if p["diagnostic"]=="t1" or p["stability"]=="both":
        require(all(c["method"]=="rhf" for c in p["cases"]),"CCSD T1 and external stability checks require RHF")
    return p


def github_raw(url):
    # Permalinks only. No branch names, credentials, query, alternate ports or redirection.
    m=re.fullmatch(r"https://(github\.com|raw\.githubusercontent\.com)/([A-Za-z0-9_-]{1,100})/"
                   r"([A-Za-z0-9_.-]{1,100})/(blob/)?([0-9a-fA-F]{40})/([A-Za-z0-9_./-]{1,380})",url)
    require(m is not None,"Use a public HTTPS GitHub file permalink containing the full 40-character commit")
    host,owner,repo,blob,commit,name=m.groups()
    require(bool(blob)==(host=="github.com") and all(x not in ("",".","..") for x in [repo,*name.split("/")]) and
            Path(name).suffix.lower() in SOURCE_SUFFIXES,"Invalid source path or language")
    return f"https://raw.githubusercontent.com/{owner}/{repo}/{commit}/{name}"


def fetch_source(url,output=None,sha256=None):
    import urllib.request
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self,*args):
            raise ValueError("Source redirect refused")
    raw=github_raw(url)
    with urllib.request.build_opener(NoRedirect).open(raw,timeout=25) as response:
        require(response.status==200 and response.geturl()==raw,"Unexpected source response")
        data=response.read(1048577)
    require(0<len(data)<=1048576 and b"\x00" not in data,"Expected UTF-8 source up to 1 MiB")
    data.decode("utf-8-sig")
    pin=digest(data)
    if sha256 is not None:
        require(pin==sha256,"Source SHA-256 mismatch")
    meta=dict(url=raw,sha256=pin,bytes=len(data),executed=False)
    if output:
        target=Path(output)
        require(target.suffix.lower()==Path(raw).suffix.lower(),"Keep the original source extension")
        provenance=target.with_name(target.name+".source.json")
        require(not target.exists() and not provenance.exists(),"Destination exists")
        with target.open("xb") as stream:
            stream.write(data)
        with provenance.open("x",encoding="utf-8") as stream:
            stream.write(canonical(meta))
    return meta


def trusted(path,pin,approved):
    require(approved is True and isinstance(pin,str) and re.fullmatch("[0-9a-f]{64}",pin),
            "A local plugin needs --trust-code and its exact --sha256 digest")
    f=Path(path)
    require(f.is_absolute() and f.is_file() and not f.is_symlink() and f.suffix.lower() in NATIVE|{".py"},
            "Select a regular absolute local .py or native library path")
    if os.name=="nt":
        require(not str(f).startswith("\\\\"),"Network paths are not supported")
    with f.open("rb") as stream:
        raw=stream.read(32*1024*1024+1)
    require(0<len(raw)<=32*1024*1024 and digest(raw)==pin,"Plugin SHA-256 mismatch or file too large")
    return raw,f.suffix.lower()


def load_plugin(path,pin,approved):
    raw,suffix=trusted(path,pin,approved)
    if suffix==".py":
        module=types.ModuleType("aether_candidate")
        module.__file__=str(path)
        exec(compile(raw,str(path),"exec"),module.__dict__)
    else:
        # Load only a private copy of the pinned bytes. Native code is fully trusted.
        import ctypes
        import numpy as np
        private=Path.cwd()/("candidate"+suffix)
        with private.open("xb") as f:
            f.write(raw)
        lib=ctypes.CDLL(str(private))
        fn=lib.aether_hcore
        array=np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags=("C_CONTIGUOUS","ALIGNED"))
        fn.argtypes=[ctypes.c_int,array,array,array]
        fn.restype=ctypes.c_int
        def configure(ctx):
            ds=np.zeros_like(ctx.hcore,order="C")
            result=fn(ctx.n,ctx.overlap.copy(order="C"),ctx.hcore.copy(order="C"),ds)
            require(result==0,"Native aether_hcore failed")
            ctx.add_hamiltonian(ds)
        module=types.SimpleNamespace(configure=configure)
    hooks={k:getattr(module,k) for k in ("configure","solve","optimize","correction") if hasattr(module,k)}
    require(hooks and all(callable(fn) for fn in hooks.values()),"Define configure, solve, optimize or correction")
    require("optimize" not in hooks or len(hooks)==1,"An optimizer must be the only hook so gradient and Hamiltonian match")
    return hooks


def probe():
    result=dict(available=False,devices=0)
    try:
        if importlib.util.find_spec("gpu4pyscf") is None or importlib.util.find_spec("cupy") is None:
            return {**result,"reason":"GPU4PySCF or CuPy unavailable"}
        import cupy
        import gpu4pyscf
        n=int(cupy.cuda.runtime.getDeviceCount())
        if n>0:
            return dict(available=True,devices=n,cupy=cupy.__version__,gpu4pyscf=getattr(gpu4pyscf,"__version__","unknown"))
        result["reason"]="No visible CUDA devices"
    except Exception as error:
        result["reason"]="CUDA probe failed: "+type(error).__name__
    return result


class IntegralCache:
    """In-memory exact AO cache for a single solver process."""
    def __init__(self,p):
        self.limit=p["cacheMB"]*1048576
        self.entries=OrderedDict()
        self.size=0

    def prepare(self,ctx):
        m=ctx.mol
        key=ctx.key
        size=ctx.n*(ctx.n+1)//2
        cost=8*(size*(size+1)//2+2*ctx.n**2)
        if ctx.backend=="gpu" or cost>self.limit:
            return "skipped"
        status="hit" if key in self.entries else "miss"
        if status=="hit":
            h,s,g=self.entries.pop(key)
        else:
            while self.entries and self.size+cost>self.limit:
                arrays=self.entries.popitem(last=False)[1]
                self.size-=sum(a.nbytes for a in arrays)
            h,s,g=ctx.mf.get_hcore(),ctx.mf.get_ovlp(),m.intor("int2e",aosym="s8")
            self.size+=sum(a.nbytes for a in (h,s,g))
        self.entries[key]=(h,s,g)
        ctx.mf._eri=g
        ctx.mf.get_hcore=lambda *a,**kw:h.copy()
        ctx.mf.get_ovlp=lambda *a,**kw:s.copy()
        return status


def build_molecule(c,p):
    from pyscf import gto
    m=gto.M(atom=[(a["el"],tuple(a[k] for k in "xyz")) for a in c["atoms"]],basis=c["basis"],
            charge=c["charge"],spin=0,unit="Angstrom",max_memory=p["memoryMB"],verbose=0)
    require(m.nelectron//2<m.nao_nr()<=512,"Use a basis with virtual orbitals and at most 512 AOs")
    return m


def make_scf(m,method,p):
    from pyscf import scf,dft
    if method in XC:
        mf=dft.RKS(m,xc=XC[method])
        mf.grids.level=p["grid"]
    else:
        mf=scf.RHF(m)
    mf.conv_tol=p["convTol"]
    mf.max_cycle=p["maxCycle"]
    mf.chkfile=None
    return mf


def finite_array(value,shape):
    import numpy as np
    a=np.asarray(value)
    require(a.shape==shape and a.dtype.kind in "fiu" and np.isfinite(a).all(),"Non-finite or incorrectly shaped array")
    return np.ascontiguousarray(a,dtype=np.float64)


class Context:
    """Public CPU plugin API. All Hamiltonians, energies and coordinates are atomic units."""
    def __init__(self,c,p,backend,cache):
        self.case=c
        self.settings=p
        self.backend=backend
        self.mol=build_molecule(c,p)
        self.mf=make_scf(self.mol,c["method"],p)
        self.n=self.mol.nao_nr()
        self.nocc=self.mol.nelectron//2
        self.key=digest(canonical({k:c[k] for k in ("atoms","basis","charge","multiplicity")}).encode())
        self.cache=cache.prepare(self)
        self.hcore=self.mf.get_hcore()
        self.overlap=self.mf.get_ovlp()
        self.dm=None
        self.custom=False
        self.cycles=0

    def eri(self):
        """Return chemist-notation AO integrals (ij|kl) in a dense, independent array."""
        from pyscf import ao2mo
        require(self.n<=48,"Dense ERI export is limited to 48 AOs")
        if self.mf._eri is None:
            return self.mol.intor("int2e",aosym="s1")
        return ao2mo.restore(1,self.mf._eri,self.n).copy()

    def fock(self,dm=None):
        density=self.dm if dm is None else dm
        require(density is not None,"A density is required before SCF")
        d=finite_array(density,(self.n,self.n))
        return self.mf.get_fock(dm=d)

    def add_hamiltonian(self,delta):
        import numpy as np
        d=finite_array(delta,(self.n,self.n))
        require(np.max(np.abs(d-d.T))<1e-10,"Hamiltonian must be real symmetric")
        self.hcore=self.hcore+d
        self.mf.get_hcore=lambda *a,**kw:self.hcore.copy()
        self.custom=True

    def define_xc(self,eval_xc,xctype="LDA",hybrid=0.):
        require(self.case["method"] in XC and xctype in ("LDA","GGA") and callable(eval_xc) and
                number(hybrid,0,1),"Custom functionals require an RKS case, LDA/GGA and a callback")
        self.mf.define_xc_(eval_xc,xctype=xctype,hyb=hybrid)
        self.custom=True

    def validate_density(self,dm):
        import numpy as np
        dm=finite_array(dm,(self.n,self.n))
        s=self.overlap
        require(np.max(abs(dm-dm.T))<1e-7 and abs(np.trace(dm@s)-self.mol.nelectron)<1e-5 and
                np.max(abs(dm@s@dm-2*dm))<1e-5,"Density is not a valid closed-shell projector")
        return dm

    def gradient(self,positions):
        import numpy as np
        x=finite_array(positions,(self.mol.natm,3))
        require(np.max(abs(x))<2e4 and all(np.linalg.norm(u-v)>.3 for i,u in enumerate(x) for v in x[:i]),
                "Invalid optimization geometry in bohr")
        m=self.mol.set_geom_(x,unit="Bohr",inplace=False)
        mf=make_scf(m,self.case["method"],self.settings)
        energy=mf.kernel()
        require(mf.converged and math.isfinite(energy),"SCF failed at trial geometry")
        g=mf.nuc_grad_method()
        if hasattr(g,"grid_response"):
            g.grid_response=True
        return float(energy),finite_array(g.kernel(),x.shape)


def project(ctx,states):
    """Select the nearest compatible occupied space in a common Cartesian frame."""
    import numpy as np
    from pyscf.scf.addons import project_mo_nr2nr
    c=ctx.case
    distance=ctx.settings["maxRmsd"]
    selected=None
    for prev in states:
        orig=prev["case"]
        if orig["method"]!=c["method"] or orig["charge"]!=c["charge"]:
            continue
        if [a["el"] for a in orig["atoms"]]!=[a["el"] for a in c["atoms"]]:
            continue
        rmsd=math.sqrt(sum(sum((x[k]-y[k])**2 for k in "xyz") for x,y in zip(c["atoms"],orig["atoms"]))/len(c["atoms"]))
        if rmsd<=distance:
            selected,distance=prev,rmsd
    if not selected:
        return None,dict(kind="cold")
    orig=selected["case"]
    old=build_molecule(orig,ctx.settings)
    coeff=finite_array(selected["occupied"],(old.nao_nr(),ctx.nocc))
    require(np.max(abs(coeff.T@old.intor_symmetric("int1e_ovlp")@coeff-np.eye(ctx.nocc)))<1e-5,
            "Incoming occupied orbitals fail the AO overlap check")
    same_basis=orig["basis"]==c["basis"]
    kind="reuse" if distance==0 and same_basis else "geometry" if same_basis else "basis"
    if kind!="reuse":
        coeff=project_mo_nr2nr(old,coeff,ctx.mol)
    vals,vecs=np.linalg.eigh(coeff.T@ctx.overlap@coeff)
    info=dict(kind=kind,source=orig["name"],sourceBasis=orig["basis"],rmsdAngstrom=distance,minNorm=float(vals[0]))
    if not np.isfinite(vals).all() or vals[0]<.05:
        return None,{**info,"kind":"rejected"}
    orth=coeff@(vecs/np.sqrt(vals))@vecs.T
    return ctx.validate_density(2*orth@orth.T),info


def execute_scf(ctx,hooks,dm0):
    import numpy as np
    mf=ctx.mf
    if "solve" in hooks:
        guess=mf.get_init_guess() if dm0 is None else dm0
        density=ctx.validate_density(hooks["solve"](ctx,np.array(guess)))
        f=ctx.fock(density)
        mf.mo_energy,mf.mo_coeff=mf.eig(f,ctx.overlap)
        mf.mo_occ=mf.get_occ(mf.mo_energy,mf.mo_coeff)
        require(np.max(abs(density-mf.make_rdm1()))<2e-5,"Custom solver is not an Aufbau fixed point")
        mf.e_tot=mf.energy_tot(dm=density)
        mf.converged=True
    else:
        if ctx.backend=="gpu":
            import cupy
            mf=mf.to_gpu()
            require(type(mf).__module__.startswith("gpu4pyscf."),"GPU4PySCF conversion unavailable")
            if dm0 is not None:
                dm0=cupy.asarray(dm0)
        mf.kernel(dm0=dm0)
        ctx.cycles=int(getattr(mf,"cycles",0))
        if ctx.backend=="gpu":
            ctx.mf=mf=mf.to_cpu()
    require(mf.converged and np.isfinite(mf.e_tot),"SCF did not converge")
    ctx.dm=ctx.validate_density(mf.make_rdm1())
    f=ctx.fock()
    s=ctx.overlap
    error=float(np.max(abs(f@ctx.dm@s-s@ctx.dm@f)))
    require(error<max(1e-5,5*math.sqrt(ctx.settings["convTol"])),"Fock-density stationarity check failed")
    delta=abs(float(mf.energy_tot(dm=ctx.dm))-float(mf.e_tot))
    require(delta<max(1e-7,5*ctx.settings["convTol"]),"Recomputed SCF energy differs from solver result")
    return f,error


def configure(ctx,hooks):
    if "configure" in hooks:
        hooks["configure"](ctx)


def run_case(c,p,backend,cache,states,hooks):
    import numpy as np
    start=time.perf_counter()
    ctx=Context(c,p,backend,cache)
    optimized=None
    if "optimize" in hooks:
        require(ctx.mol.natm>=2,"Optimization needs at least two atoms")
        x=finite_array(hooks["optimize"](ctx.mol.atom_coords().copy(),ctx.gradient),(ctx.mol.natm,3))
        _,g=ctx.gradient(x)
        require(np.max(abs(g))<1.e-4,"Custom optimizer did not reach gradient tolerance")
        from pyscf.lib import param
        atoms=[dict(el=a["el"],x=float(v[0]),y=float(v[1]),z=float(v[2])) for a,v in zip(c["atoms"],x*param.BOHR)]
        c=validate_case({**c,"atoms":atoms})
        optimized=dict(atoms=atoms,maxGradientHaPerBohr=float(np.max(abs(g))))
        ctx=Context(c,p,backend,cache)
    configure(ctx,hooks)
    require(not p["matrices"] or ctx.n<=20,"Full JSON matrices require at most 20 AOs")
    require(p["diagnostic"]=="none" or ctx.n<=80,"T1 diagnostic requires at most 80 AOs")
    dm0,source=project(ctx,states) if p["reuse"] else (None,dict(kind="disabled"))
    begin=time.perf_counter()
    fock,error=execute_scf(ctx,hooks,dm0)
    duration=time.perf_counter()-begin
    mf=ctx.mf
    energy=float(mf.e_tot)
    correction=0.
    if "correction" in hooks:
        v=hooks["correction"](ctx)
        require(not isinstance(v,(bool,str)) and np.isscalar(v) and np.isrealobj(v) and np.isfinite(v),
                "Correction must be a finite scalar in Ha")
        correction=float(v)
    row=dict(name=c["name"],basis=c["basis"],method=c["method"],scfEnergy=energy,correction=correction,
             energy=energy+correction,aoCount=ctx.n,initial=source,integralCache=ctx.cache,integralKey=ctx.key,
             cycles=ctx.cycles,residual=error,scfSeconds=duration,backend=backend,optimized=optimized)
    if p["stability"]!="none":
        both=p["stability"]=="both"
        _,_,inside,outside=mf.stability(external=both,return_status=True)
        require(inside is not None and (not both or outside is not None),"Stability check unavailable")
        row["stability"]=dict(internal=bool(inside),external=bool(outside) if both else None)
    if p["verifyWarm"] and dm0 is not None:
        cold=Context(c,p,backend,cache)
        configure(cold,hooks)
        execute_scf(cold,hooks,None)
        diff=energy-float(cold.mf.e_tot)
        row["coldCheck"]=dict(deltaHa=diff,cycles=cold.cycles,agrees=abs(diff)<=max(1e-7,p["convTol"]*10))
    if p["diagnostic"]=="t1":
        from pyscf import cc
        wf=cc.CCSD(mf)
        wf.kernel()
        require(wf.converged,"CCSD failed during T1 diagnostic")
        row["t1"]=float(wf.get_t1_diagnostic())
        row["ccsdEnergy"]=float(wf.e_tot)
    if p["matrices"]:
        row["matrices"]=dict(overlap=ctx.overlap.tolist(),hcore=ctx.hcore.tolist(),density=ctx.dm.tolist(),
                             fock=fock.tolist(),eri=ctx.eri().tolist())
    row["seconds"]=time.perf_counter()-start
    # Failed stability or a conflicting cold solve excludes this state from later guesses.
    stable=row.get("stability",{})
    eligible=stable.get("internal",True) and stable.get("external") is not False and row.get("coldCheck",{}).get("agrees",True)
    row["eligibleForReuse"]=bool(eligible)
    if p["reuse"] and eligible:
        states.append(dict(case=c,occupied=mf.mo_coeff[:,mf.mo_occ>0].tolist()))
        del states[:-12]
    return row


def state_packet(state,pin):
    packet=dict(format="aether.occupied.v1",pluginSHA256=pin,**state)
    return {**packet,"checksum":digest(canonical(packet).encode())}


def decode_state(packet,pin):
    require(isinstance(packet,dict) and set(packet)=={"format","case","occupied","checksum","pluginSHA256"} and
            packet["format"]=="aether.occupied.v1" and packet["pluginSHA256"]==pin,"Wrong state or plugin")
    data={k:v for k,v in packet.items() if k!="checksum"}
    require(digest(canonical(data).encode())==packet["checksum"],"Occupied state checksum mismatch")
    return dict(case=validate_case(data["case"]),occupied=data["occupied"])


def worker(payload,hooks,pin):
    p=validate(payload["settings"])
    backend=p["backend"]
    require(backend in ("cpu","gpu"),"Expected a resolved backend")
    require(not hooks or backend=="cpu","Candidate hooks are CPU only")
    import numpy
    import scipy
    import pyscf
    pyscf.lib.num_threads(p["cores"])
    cache=IntegralCache(p)
    states=[]
    if payload.get("seed") is not None:
        states.append(decode_state(payload["seed"],pin))
    rows=[]
    for i,c in enumerate(p["cases"]):
        samples=[]
        for j in range(p["repeat"]):
            row=run_case(c,p,backend,cache,states,hooks)
            samples.append(row)
        last=samples[-1]
        fields=("initial","integralCache","cycles","energy","scfEnergy","residual","scfSeconds","seconds","stability","coldCheck")
        last["trials"]=[{k:r[k] for k in fields if k in r} for r in samples]
        last["medianSeconds"]=statistics.median(r["seconds"] for r in samples)
        last["spreadHa"]=max(r["energy"] for r in samples)-min(r["energy"] for r in samples)
        last["index"]=i
        rows.append(last)
    output=dict(rows=rows,versions=dict(pyscf=pyscf.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
                                       python=sys.version.split()[0]))
    if payload.get("state") and states and rows[-1]["eligibleForReuse"]:
        output["state"]=state_packet(states[-1],pin)
    return output


def select_devices(p,hardware,plugin):
    if plugin:
        require(p["backend"]!="gpu","Plugins require CPU mode")
        return [None]
    if p["backend"]=="cpu":
        return [None]
    if not hardware["available"]:
        require(p["backend"]=="auto",hardware.get("reason","No GPU available"))
        return [None]
    ids=p["devices"] or [0]
    require(max(ids)<hardware["devices"] and len(ids)<=len(p["cases"]),"Check visible device IDs and case count")
    return ids


@contextlib.contextmanager
def worker_directory():
    # Windows may release an image mapping shortly after the process exits.
    temp=tempfile.TemporaryDirectory(prefix="aether-method-")
    try:
        yield temp.name
    finally:
        for i in range(40):
            try:
                temp.cleanup()
                break
            except PermissionError:
                if i==39 or os.name!="nt":
                    raise
                time.sleep(.1)


def launch(p,device,plugin,pin,approved,seed,want_state):
    with worker_directory() as temp:
        path=Path(temp)
        env={k:v for k,v in os.environ.items() if k.upper() in {
            "SYSTEMROOT","WINDIR","PATH","PATHEXT","LANG","LC_ALL","LD_LIBRARY_PATH","DYLD_LIBRARY_PATH",
            "CUDA_HOME","CUDA_PATH","COMSPEC","SYSTEMDRIVE","NUMBER_OF_PROCESSORS","PROCESSOR_ARCHITECTURE"}}
        for key in ("HOME","USERPROFILE","TMPDIR","TMP","TEMP","XDG_CACHE_HOME","LOCALAPPDATA","APPDATA"):
            env[key]=temp
        for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
            env[key]=str(p["cores"])
        visible=os.environ.get("CUDA_VISIBLE_DEVICES")
        env["CUDA_VISIBLE_DEVICES"]="" if device is None else (visible.split(",")[device].strip() if visible else str(device))
        cmd=[sys.executable,"-I","-X","utf8","-B",str(Path(__file__).resolve()),"--worker"]
        if plugin:
            raw,ext=trusted(plugin,pin,approved)
            candidate=path/("approved"+ext)
            candidate.write_bytes(raw)
            cmd.extend(["--plugin",str(candidate),"--sha256",pin,"--trust-code"])
        payload=dict(settings={**p,"backend":"cpu" if device is None else "gpu","devices":[]},seed=seed,state=want_state)
        proc=subprocess.run(cmd,input=canonical(payload).encode(),cwd=temp,env=env,stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE,timeout=p["timeout"],shell=False)
        if proc.returncode:
            message=proc.stderr.decode("utf-8",errors="replace").strip().splitlines()
            raise RuntimeError(message[-1][:800] if message else "Solver process failed")
        result=json.loads(proc.stdout)
        require(isinstance(result,dict) and len(result["rows"])==len(p["cases"]),"Unexpected solver output")
        for row in result["rows"]:
            require(number(row["energy"],-1e12,1e12) and number(row["residual"],0,.01),"Invalid solver energy or residual")
            row["device"]=device
        return result


def compute(spec,*,plugin=None,sha256=None,trust_code=False,seed=None,save_state=False):
    """Compare a reviewed local method with unmodified PySCF in separate processes."""
    p=validate(spec)
    if plugin:
        trusted(plugin,sha256,trust_code)
    else:
        require(sha256 is None and not trust_code,"Choose a plugin before approving a hash")
    hardware=probe() if p["backend"]!="cpu" and not plugin else dict(available=False,reason="CPU requested or trusted plugin")
    devices=select_devices(p,hardware,plugin)
    require(not (len(devices)>1 and (seed or save_state)),"A saved state requires a single worker")
    if p["matrices"]:
        require(len(p["cases"])<=4,"Full matrices limited to four cases")
    require(not save_state or p["reuse"],"Enable reuse before saving occupied orbitals")
    if seed is not None:
        decode_state(seed,sha256)
    def task(index):
        ids=list(range(index,len(p["cases"]),len(devices)))
        subset={**p,"cases":[p["cases"][i] for i in ids]}
        result=launch(subset,devices[index],plugin,sha256,trust_code,seed,save_state)
        for row,idx in zip(result["rows"],ids):
            row["index"]=idx
        return result
    start=time.perf_counter()
    baseline=None
    if plugin:
        # Reference results are created before (and outside) the plugin interpreter.
        baseline=launch(p,None,None,None,False,None,False)
    with ThreadPoolExecutor(max_workers=len(devices)) as pool:
        parts=list(pool.map(task,range(len(devices))))
    rows=sorted([r for part in parts for r in part["rows"]],key=lambda r:r["index"])
    result=dict(format="aether.method-lab.result.v1",settings=p,hardware=hardware,pluginSHA256=sha256,rows=rows,
                versions=parts[0]["versions"],elapsedSeconds=time.perf_counter()-start)
    if baseline:
        diffs=[]
        for r,ref in zip(rows,baseline["rows"]):
            diff=r["energy"]-ref["energy"]
            r["baseline"]=ref
            r["deltaHa"]=diff
            r["differentGeometry"]=r.get("optimized") is not None
            diffs.append(diff)
        result["comparison"]=dict(meanAbsoluteHa=statistics.mean(map(abs,diffs)),
                                  rmsHa=math.sqrt(statistics.mean(v*v for v in diffs)),
                                  maxAbsoluteHa=max(map(abs,diffs)))
    if save_state:
        require("state" in parts[0],"Cannot save unstable or unverified final state")
        result["state"]=parts[0]["state"]
    canonical(result)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",nargs="?",help="Batch JSON, stdin by default")
    parser.add_argument("--plugin",type=Path)
    parser.add_argument("--sha256")
    parser.add_argument("--trust-code",action="store_true",help="I inspected this local code and allow execution with my OS privileges")
    parser.add_argument("--probe",action="store_true")
    parser.add_argument("--fetch",metavar="GITHUB_PERMALINK")
    parser.add_argument("--output",type=Path,help="New source file for --fetch only")
    parser.add_argument("--read-state",type=Path)
    parser.add_argument("--save-state",type=Path)
    parser.add_argument("--worker",action="store_true",help=argparse.SUPPRESS)
    a=parser.parse_args()
    if a.fetch or a.probe:
        require(not (a.input or a.plugin or a.worker or a.trust_code or a.read_state or a.save_state or a.fetch and a.probe),
                "Inspect or fetch source separately from execution")
        require(a.fetch or not (a.sha256 or a.output),"Use --output only with --fetch")
        result=fetch_source(a.fetch,a.output,a.sha256) if a.fetch else probe()
    else:
        require(not a.output,"Use --output only with --fetch")
        if a.input:
            raw=Path(a.input).read_bytes()
        else:
            raw=sys.stdin.buffer.read(16*1024*1024+1)
        require(len(raw)<=16*1024*1024,"Input limit is 16 MiB")
        obj=json.loads(raw.decode("utf-8-sig"))
        if a.worker:
            require(not a.input and not (a.read_state or a.save_state),"Worker uses only standard input")
            require(a.plugin or not (a.sha256 or a.trust_code),"Worker plugin missing")
            with contextlib.redirect_stdout(sys.stderr):
                hooks=load_plugin(a.plugin,a.sha256,a.trust_code) if a.plugin else {}
                result=worker(obj,hooks,a.sha256)
        else:
            if a.save_state:
                require(not a.save_state.exists(),"Output state path exists")
            if a.read_state:
                require(a.read_state.stat().st_size<=12*1024*1024,"State file too large")
            seed=json.loads(a.read_state.read_text(encoding="utf-8-sig")) if a.read_state else None
            result=compute(obj,plugin=a.plugin,sha256=a.sha256,trust_code=a.trust_code,
                           seed=seed,save_state=bool(a.save_state))
            if a.save_state:
                with a.save_state.open("x",encoding="utf-8") as f:
                    f.write(canonical(result.pop("state")))
    print(canonical(result))


if __name__=="__main__":
    try:
        main()
    except Exception as e:
        print(f"{type(e).__name__}: {e}",file=sys.stderr)
        raise SystemExit(1)
