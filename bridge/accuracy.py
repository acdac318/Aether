"""Aether local PySCF single-point convergence checks and bounded timing trials."""
import argparse
import contextlib
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time

ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La "
            "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()
BASES = ("sto-3g", "6-31g", "cc-pvdz", "def2-svp")
METHODS = ("rhf", "pbe", "b3lyp", "pbe0")


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def integer(x, lo, hi):
    return type(x) is int and lo <= x <= hi


def validate_atoms(spec, extended=False):
    atoms, q, m = spec.get("atoms"), spec.get("charge"), spec.get("multiplicity")
    check(isinstance(atoms, list) and 1 <= len(atoms) <= 160, "Expected 1 to 160 atoms")
    check(integer(q,-50,50) and integer(m,1,21 if extended else 1), "Invalid charge or spin")
    elements = ELEMENTS if extended else ELEMENTS[:18]
    electrons = -q
    for i, atom in enumerate(atoms):
        check(isinstance(atom,dict) and set(atom)=={"el","x","y","z"} and atom["el"] in elements and
              all(finite(atom[v]) and abs(atom[v]) <= 10000 for v in "xyz"), "Invalid atom %d" % (i+1))
        electrons += elements.index(atom["el"])+1
        for b in atoms[:i]:
            check(sum((atom[v]-b[v])**2 for v in "xyz") >= .0025, "Overlapping atoms")
    check(electrons >= max(1,m-1) and (electrons-m+1)%2 == 0, "Incompatible spin and electron count")


def peak_memory():
    try:
        if os.name == "nt":
            import ctypes as ct
            from ctypes import wintypes as wt
            class Counters(ct.Structure):
                _fields_ = [("cb",wt.DWORD),("faults",wt.DWORD),("peak",ct.c_size_t),
                            ("rest",ct.c_size_t*7)]
            counters = Counters()
            counters.cb = ct.sizeof(counters)
            current = ct.windll.kernel32.GetCurrentProcess
            current.restype = wt.HANDLE
            fn = ct.windll.psapi.GetProcessMemoryInfo
            fn.argtypes = [wt.HANDLE,ct.POINTER(Counters),wt.DWORD]
            return counters.peak / 1048576 if fn(current(),ct.byref(counters),counters.cb) else None
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1048576 if sys.platform=="darwin" else 1024)
    except (AttributeError, OSError, ImportError):
        return None


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def alkane(size):
    """Straight-chain CnH(2n+2), 1.54/1.09 Å, ideal tetrahedral angles."""
    check(type(size) is int and 8 <= size <= 152 and size % 3 == 2, "Use an atom count 3n+2, 2 <= n <= 50")
    n = (size - 2) // 3
    a, b = math.sqrt(2/3), math.sqrt(1/3)
    atoms = []
    for i in range(n):
        x, y = 1.54*a*i, (i % 2)*1.54*b
        direction = (-1)**i
        atoms.append(dict(el="C", x=x, y=y, z=0.))
        for sign in (-1, 1):
            atoms.append(dict(el="H", x=x, y=y-1.09*b*direction, z=1.09*a*sign))
        if i in (0, n-1):
            atoms.append(dict(el="H", x=x+1.09*a*(1 if i else -1), y=y+1.09*b*direction, z=0.))
    return atoms


def single(spec, trial):
    """One fresh process per trial. Do not reuse a converged density for the timed comparison."""
    validate_atoms(spec, True)
    check(spec["basis"] in (*BASES,"def2-tzvp","cc-pvtz","6-31g*","aug-cc-pvdz"), "Unsupported basis")
    check(spec["method"] in (*METHODS,"hf","mp2","ccsd(t)","fci"), "Unsupported method")
    cores = trial["cores"]
    check(integer(cores,1,4) and integer(spec["memoryMB"],256,4096) and integer(spec["maxCycles"],1,200),
          "Invalid resource setting")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = str(cores)
    import numpy
    import pyscf
    from pyscf import gto, scf, dft, lib
    lib.num_threads(cores)
    start = time.perf_counter()
    heavy = {a["el"] for a in spec["atoms"] if ELEMENTS.index(a["el"])>=36}
    ecp = spec.get("ecp")
    if heavy:
        check(ecp in ("def2-svp","def2-tzvp") and spec["basis"].startswith("def2-") and
              not heavy.intersection(ELEMENTS[57:71]), "Provide matching def2 ECP for heavy atoms")
    else:
        check(ecp is None, "No atoms eligible for def2 ECP")
    check(not (spec.get("x2c") and heavy), "Do not combine scalar X2C with an ECP")
    mol = gto.M(atom=[(a["el"], (a["x"], a["y"], a["z"])) for a in spec["atoms"]],
                charge=spec["charge"], spin=spec["multiplicity"]-1, basis=spec["basis"],
                ecp={el:ecp for el in heavy},
                unit="Angstrom", max_memory=spec["memoryMB"], verbose=0)
    check(all(mol.atom_nelec_core(i)>0 for i,a in enumerate(spec["atoms"]) if a["el"] in heavy),
          "ECP not applied to every heavy atom")
    nao = mol.nao_nr()
    check(nao <= 450 and nao*nao*8*160 < spec["memoryMB"]*10**6,
          "Increase the memory allowance or reduce the basis, up to 450 AOs")
    method = spec["method"]
    if method in ("rhf","hf","fci","ccsd(t)","mp2"):
        check(not mol.spin or method == "hf", "Use hf for open-shell calculations")
        mf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
        mf.xc = method
        mf.grids.level = trial["grid"]
        mf.small_rho_cutoff = 0
    if spec.get("x2c"):
        mf = mf.x2c()
    if trial["fitting"]:
        mf = mf.density_fit()
    if trial["device"] == "gpu":
        import cupy, gpu4pyscf
        mf = mf.to_gpu()
        check(type(mf).__module__.startswith("gpu4pyscf."), "GPU conversion failed")
    mf.conv_tol = trial["scfToleranceHa"]
    mf.conv_tol_grad = math.sqrt(mf.conv_tol)
    mf.max_cycle = spec["maxCycles"]
    mf.chkfile = None
    mf.direct_scf_tol = min(1e-13, mf.conv_tol*1e-3)
    begin = time.perf_counter()
    energy = float(mf.kernel())
    extra = {"scfConverged":bool(mf.converged), "scfEnergyHa":energy if mf.converged else None}
    if mol.spin and mf.converged:
        extra["spinSquare"]=float(mf.spin_square()[0])
    if mf.converged and (method in ("mp2","fci","ccsd(t)") or spec.get("root")):
        try:
            if method=="fci":
                from pyscf import fci
                check(nao<=24 and math.comb(nao,mol.nelectron//2)**2<=50000, "FCI space limit")
                solver=fci.FCI(mf)
                solver.conv_tol=1e-12
                energy=float(solver.kernel()[0])
                check(solver.converged,"FCI did not converge")
            elif method=="ccsd(t)":
                from pyscf import cc
                check(nao<=36,"CCSD(T) space limit")
                solver=cc.CCSD(mf)
                solver.conv_tol=1e-11
                solver.conv_tol_normt=1e-9
                solver.kernel()
                check(solver.converged,"CCSD did not converge")
                energy=float(solver.e_tot+solver.ccsd_t())
            elif method=="mp2":
                from pyscf import mp
                pairs=mol.nelec[0]*(nao-mol.nelec[0])
                check(nao<=180 and 8*pairs**2*3<spec["memoryMB"]*10**6,"MP2 space exceeds working memory budget")
                solver=mp.MP2(mf)
                solver.kernel(with_t2=False)
                energy=float(solver.e_tot)
            else:
                check(not mol.spin and method in METHODS[1:], "TDA requires closed-shell DFT")
                from pyscf import tdscf
                td=tdscf.TDA(mf)
                td.nstates=spec["root"]
                td.conv_tol=1e-7
                states,_=td.kernel()
                check(len(states)>=td.nstates and all(td.converged),"TDA root unavailable")
                energy=float(states[td.nstates-1])
                extra["observable"]="TDA singlet excitation"
        except Exception as exc:
            extra["error"]=str(exc)[:200]
    if trial["device"] == "gpu":
        cupy.cuda.get_current_stream().synchronize()
        extra["gpuPoolReservedMiB"]=cupy.get_default_memory_pool().total_bytes()/1048576
        extra["gpu4pyscf"]=getattr(gpu4pyscf,"__version__",None)
    end = time.perf_counter()
    check(math.isfinite(energy), "Engine returned non-finite energy")
    done=bool(mf.converged and "error" not in extra)
    return {**trial, **extra, "converged":done,
            "energyHa": energy if done else None, "cycles": int(getattr(mf, "cycles", 0)),
            "basisFunctions": nao, "seconds": end-start, "kernelSeconds": end-begin,
            "engine": type(mf).__module__, "pyscf": pyscf.__version__, "numpy": numpy.__version__}


def launch(payload, timeout):
    check(timeout > 0, "No remaining time")
    begin = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="aether-scf-") as tmp:
        env = {**os.environ, "TMPDIR": tmp, "TEMP": tmp, "TMP": tmp, "PYSCF_TMPDIR": tmp,
               "PYSCF_CONFIG_FILE": os.devnull}
        run = subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(Path(__file__).resolve()), "--worker"],
                             input=json.dumps(payload), capture_output=True, text=True, encoding="utf-8",
                             cwd=tmp, check=False, timeout=timeout, env=env)
        if run.returncode:
            raise RuntimeError("PySCF trial exited with status %d" % run.returncode)
        result = json.loads(run.stdout.strip().splitlines()[-1])
        result["wallSeconds"] = time.perf_counter() - begin
        return result


def profile(cores, tolerance, grid=0, device="cpu", fitting=False):
    return dict(cores=cores, scfToleranceHa=tolerance, grid=grid, device=device, fitting=fitting)


def benchmark(sizes, cores=2, seconds=240):
    check(1 <= len(sizes) <= 10, "Use 1 to 10 alkane sizes")
    start = time.perf_counter()
    results = []
    for count in sizes:
        atoms = alkane(count)
        n = (count-2)//3
        spec = dict(atoms=atoms, method="rhf", basis="sto-3g", charge=0, multiplicity=1,
                    maxCycles=48, memoryMB=1024)
        entry = dict(atomCount=count, formula="C%dH%d" % (n, 2*n+2), specSHA256=digest(spec),input=spec)
        try:
            trial = launch(dict(spec=spec, trial=profile(cores, 1e-8)), seconds - (time.perf_counter()-start))
        except subprocess.TimeoutExpired:
            results.append({**entry, "status":"deadline"})
            break
        results.append({**entry, **trial})
        print(count, "atoms", trial.get("energyHa"), "Ha in", round(trial["wallSeconds"], 3),
              "wall seconds", file=sys.stderr, flush=True)
        if time.perf_counter()-start >= seconds:
            break
    return dict(format="aether.benchmark.v1", method="rhf", basis="sto-3g",
                machine=platform.machine(), system=platform.system(), python=platform.python_version(),
                requestedSizes=sizes, peakMemoryMiB=max((r.get("peakMemoryMiB") or 0 for r in results),default=0) or None,
                calculationSuccessRate=sum(bool(r.get("converged")) for r in results)/len(sizes),
                gpuUsage="cpu-only", generatedGeometry="unrelaxed ideal tetrahedral all-trans alkanes",
                elapsedSeconds=time.perf_counter()-start, rows=results)


DEFAULTS=dict(format="aether.accuracy.v1",method="rhf",basis="sto-3g",charge=0,multiplicity=1,
              toleranceHa=1e-6,cores=2,memoryMB=1024,maxSeconds=120,maxTrials=8,maxCycles=80,
              device="cpu",candidateMethods=[],referenceHa=None,referenceLabel=None)


def prepared(raw):
    check(isinstance(raw,dict) and raw.keys()<=DEFAULTS.keys()|{"atoms"},"Unexpected job field")
    s={**DEFAULTS,**raw}
    check(s["format"]==DEFAULTS["format"],"Unsupported job format")
    validate_atoms(s)
    check(s["method"] in METHODS and s["basis"] in BASES and s["device"] in ("auto","cpu","gpu"),
          "Unsupported method, basis or device")
    check(integer(s["cores"],1,4) and integer(s["memoryMB"],256,4096) and integer(s["maxTrials"],2,32) and
          integer(s["maxSeconds"],1,2**53-1) and integer(s["maxCycles"],1,200),"Check resource limits")
    check(finite(s["toleranceHa"]) and 1e-11<=s["toleranceHa"]<=.01,"Tolerance must lie in 1e-11 to .01 Ha")
    if s["referenceHa"] is not None:
        check(finite(s["referenceHa"]) and isinstance(s["referenceLabel"],str) and
              0<len(s["referenceLabel"].strip())<=512,"Include reference label and finite reference energy")
    candidates=s["candidateMethods"]
    check(type(candidates) is list and len(candidates)<=4 and all(m in METHODS for m in candidates) and
          (not candidates or s["referenceHa"] is not None),"Alternative methods require a reference energy")
    return s


def wheel_lock(root):
    check(root.is_dir() and not root.is_symlink(), "Expected local wheel directory")
    plans=[]
    files=sorted(root.glob("*.whl"))
    check(1<=len(files)<=200, "Supply 1 to 200 wheel files")
    for wheel in files:
        check(wheel.is_file() and not wheel.is_symlink() and
              re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+-]{1,220}\.whl",wheel.name),
              "Unexpected wheel name or link")
        h=hashlib.sha256()
        with wheel.open("rb") as stream:
            for chunk in iter(lambda:stream.read(1024**2),b""):
                h.update(chunk)
        plans.append(dict(file=wheel.name,sha256=h.hexdigest()))
    return dict(format="aether.gpu-wheelhouse.v1",wheels=plans)


def setup_gpu(lockfile,target,trust=False):
    check(lockfile.is_file() and not lockfile.is_symlink() and lockfile.stat().st_size<=1024**2,
          "Provide a local JSON lock beside the wheels")
    root=lockfile.parent
    lock=wheel_lock(root)
    check(lock==json.loads(lockfile.read_text(encoding="utf-8-sig")),"Wheel list or SHA-256 mismatch")
    names=[w["file"].split("-")[0].lower() for w in lock["wheels"]]
    check("pyscf" in names and any(k.startswith("cupy") for k in names) and
          any(k.startswith("gpu4pyscf") for k in names),"Include PySCF, CuPy, GPU4PySCF and all dependencies")
    if not trust:
        return dict(verifiedHashes=True,installed=False,wheelCount=len(names),
                    next="Review wheel provenance. Supply --trust-wheels --target NEW_DIRECTORY to install offline.")
    check(target and not Path(target).exists() and not Path(target).is_symlink(),
          "Choose a fresh local --target directory")
    envdir=Path(target).resolve()
    env={**os.environ,"PIP_CONFIG_FILE":os.devnull,"PIP_NO_INDEX":"1","PIP_DISABLE_PIP_VERSION_CHECK":"1"}
    exe=envdir/("Scripts/python.exe" if os.name=="nt" else "bin/python")
    def run(argv):
        proc=subprocess.run(argv,env=env,timeout=300,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                            text=True,encoding="utf-8",errors="replace")
        if proc.returncode:
            raise ValueError("Offline command failed. Inspect Python, venv support, platform, dependencies and wheel versions. "
                             + proc.stderr.strip()[-300:])
        return proc.stdout
    envdir.mkdir(mode=0o700)
    run([sys.executable,"-I","-B","-m","venv",str(envdir)])
    with tempfile.TemporaryDirectory(prefix="aether-lock-") as directory:
        requirements=Path(directory)/"wheels.txt"
        requirements.write_text("".join((root/w["file"]).resolve().as_uri()+" --hash=sha256:"+w["sha256"]+"\n"
                                        for w in lock["wheels"]),encoding="utf-8")
        pip=[str(exe),"-I","-B","-m","pip","--isolated","--disable-pip-version-check","--no-input","--no-cache-dir"]
        run([*pip,"install","--no-index","--no-deps","--only-binary=:all:","--require-hashes","-r",str(requirements)])
        run([*pip,"check"])
    result=json.loads(run([str(exe),"-I","-B","-X","utf8",str(Path(__file__).resolve()),"--probe-gpu"]))
    return dict(installed=True,verifiedHashes=True,lockSHA256=digest(lock),probe=result,
                interpreter="Scripts/python.exe" if os.name=="nt" else "bin/python")


def gpu_probe():
    import importlib.util
    missing=[name for name in ("pyscf","cupy","gpu4pyscf") if importlib.util.find_spec(name) is None]
    if missing:
        return dict(ready=False,missing=missing)
    import cupy
    props=cupy.cuda.runtime.getDeviceProperties(cupy.cuda.runtime.getDevice())
    name=props["name"]
    atoms=[dict(el="H",x=0,y=0,z=z) for z in (0,.74)]
    s=prepared(dict(atoms=atoms,cores=1))
    test=single(s,profile(1,1e-10,device="gpu"))
    error=abs(test["energyHa"]-(-1.1167593073964255)) if test["converged"] else None
    return dict(ready=error is not None and error<1e-7,device=name.decode() if isinstance(name,bytes) else str(name),
                cudaRuntime=cupy.cuda.runtime.runtimeGetVersion(),cupy=cupy.__version__,deltaHa=error,smoke=test)


def optimize(raw,worker=launch):
    s=prepared(raw)
    start=time.perf_counter()
    remaining=lambda:s["maxSeconds"]-(time.perf_counter()-start)
    methods=list(dict.fromkeys([s["method"]]+s["candidateMethods"]))
    warnings=["SCF and grid refinements estimate numerical stability only. No bound on basis or model error.",
              "Timings are local observations, not predicted speedups. Memory is a PySCF planning limit."]
    gpu={"ready":False,"requested":s["device"]}
    if s["device"]!="cpu":
        try:
            gpu.update(worker({"probe":True},min(remaining(),30)))
        except (OSError,RuntimeError,subprocess.TimeoutExpired,ValueError) as exc:
            gpu.update(error=type(exc).__name__)
        if not gpu["ready"]:
            warnings.append("GPU not ready. "+("No fallback requested." if s["device"]=="gpu" else "Testing CPU."))
    trials=[]
    numerical={}
    ref=s["referenceHa"]
    tolerance=s["toleranceHa"]
    def budget():
        return len(trials)<s["maxTrials"] and remaining()>.01
    def measure(method,stage,params):
        spec={**s,"method":method}
        row={"method":method,"stage":stage,"trial":len(trials)+1,**params}
        try:
            result=worker(dict(spec=spec,trial=params),max(.001,remaining()))
        except subprocess.TimeoutExpired:
            result={"error":"time budget exhausted"}
        except (RuntimeError,OSError,ValueError,IndexError) as err:
            result={"error":str(err)[:200]}
        row.update(result)
        trials.append(row)
        if not row.get("converged") or not finite(row.get("energyHa")):
            row["accepted"]=False
            row.setdefault("error","SCF did not converge")
            return None
        if ref is not None:
            row["referenceErrorHa"]=row["energyHa"]-ref
        return row

    def accepts(row,anchor):
        if row is None:return False
        row["anchorDifferenceHa"]=abs(row["energyHa"]-anchor["energyHa"])
        row["accepted"]=(row["anchorDifferenceHa"]+anchor["lastChangeHa"]<=tolerance and
                         abs(row.get("referenceErrorHa",0))<=tolerance and
                         (s["device"]!="gpu" or row["device"]=="gpu"))
        return row["accepted"]

    if s["device"]!="gpu" or gpu["ready"]:
        for method in methods:
            prev=None
            numerical[method]={"converged":False}
            for depth,scf in enumerate([1e-5,1e-7,1e-9,1e-11,1e-13]):
                if not budget():break
                row=measure(method,"refine",profile(s["cores"],scf,0 if method=="rhf" else depth+1))
                if row is None:break
                row["accepted"]=False
                if prev:
                    delta=abs(row["energyHa"]-prev["energyHa"])
                    row["lastChangeHa"]=delta
                    ok=delta<=tolerance and scf<=tolerance*.1
                    numerical[method]=dict(converged=ok,trial=row["trial"],energyHa=row["energyHa"],
                                           lastChangeHa=delta)
                    if ok:
                        accepts(row,row)
                        break
                prev=row
    anchors=[trials[record["trial"]-1] for record in numerical.values() if record["converged"]]
    variants=[]
    for anchor in anchors:
        if abs(anchor.get("referenceErrorHa",0))>tolerance:
            continue
        args=(anchor["scfToleranceHa"],anchor["grid"])
        if gpu["ready"]:
            variants.append((anchor,profile(s["cores"],*args,device="gpu")))
        if s["device"]!="gpu":
            if s["cores"]>1:variants.append((anchor,profile(1,*args)))
            if len(s["atoms"])<=64:variants.append((anchor,profile(s["cores"],*args,fitting=True)))
    for anchor,params in variants:
        if not budget():break
        accepts(measure(anchor["method"],"compare",params),anchor)
    # Repeat accepted profiles once. Reject timing winners whose recomputed values fail.
    qualified=[]
    eligible=[r for r in trials if r.get("accepted")]
    for row in eligible:
        anchor=trials[numerical[row["method"]]["trial"]-1]
        params={k:row[k] for k in profile(1,1e-7)}
        times=[row["seconds"]]
        if budget():
            repeat=measure(row["method"],"repeat",params)
            if not accepts(repeat,anchor):
                row["accepted"]=False
                continue
            times.append(repeat["seconds"])
        qualified.append(dict(method=row["method"],basis=s["basis"],**params,trial=row["trial"],
                              energyHa=row["energyHa"],timingSamples=len(times),medianSeconds=statistics.median(times)))
    choice=min(qualified,key=lambda x:(-x["timingSamples"],x["medianSeconds"]),default=None)
    if choice:
        status="reference-matched" if ref is not None else "numerically-stable"
    elif s["device"]=="gpu" and not gpu["ready"]:
        status="gpu-unavailable"
    elif remaining()<=0 or any(r.get("error")=="time budget exhausted" for r in trials):
        status="deadline"
    elif anchors and ref is not None and all(abs(r["referenceErrorHa"])>tolerance for r in anchors):
        status="reference-unmatched"
    else:
        status="unresolved"
    if len(numerical)<len(methods) or not budget():
        warnings.append("Budget reached. Candidate comparison may be incomplete.")
    if ref is not None:
        warnings.append("Reference supplied by caller for calibration. No independent holdout evaluation performed.")
    return dict(format="aether.accuracy-result.v1",status=status,converged=bool(choice),
                energyHa=choice["energyHa"] if choice else None,selected=choice,measurements=trials,
                numerical=numerical,reference=dict(energyHa=ref,label=s["referenceLabel"],verified=False,
                    errorHa=(choice["energyHa"]-ref) if choice and ref is not None else None),
                elapsedSeconds=time.perf_counter()-start,warnings=warnings,input=s,inputSHA256=digest(s),gpu=gpu)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--benchmark", nargs="?", const="14,32,62,104")
    mode.add_argument("--probe-gpu",action="store_true")
    mode.add_argument("--make-gpu-lock",type=Path,metavar="WHEEL_DIRECTORY")
    mode.add_argument("--setup-gpu",type=Path,metavar="LOCK_JSON")
    parser.add_argument("--target",metavar="NEW_DIRECTORY")
    parser.add_argument("--trust-wheels",action="store_true")
    parser.add_argument("input",nargs="?")
    parser.add_argument("--cores", type=int, default=2, choices=range(1,5))
    parser.add_argument("--seconds", type=int, default=240)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.make_gpu_lock:
        result=wheel_lock(args.make_gpu_lock)
    elif args.setup_gpu:
        result=setup_gpu(args.setup_gpu,args.target,args.trust_wheels)
    elif args.worker:
        try:
            with contextlib.redirect_stdout(sys.stderr):
                payload=json.load(sys.stdin)
                result = gpu_probe() if payload.get("probe") else single(**payload)
        except Exception as err:
            result = {"error":type(err).__name__ + ": " + str(err)[:300]}
        result["peakMemoryMiB"] = peak_memory()
    elif args.benchmark:
        check(1 <= args.seconds <= 2**53-1, "Invalid time limit")
        result = benchmark([int(x) for x in args.benchmark.split(",")], args.cores, args.seconds)
    elif args.probe_gpu:
        result={"ready":False,**launch({"probe":True},30)}
    else:
        if args.input:
            file=Path(args.input)
            check(file.is_file() and file.stat().st_size<=1024**2,"Expected JSON up to 1 MiB")
            raw=file.read_bytes()
        else:
            raw=sys.stdin.buffer.read(1024**2+1)
        check(len(raw)<=1024**2,"Input exceeds 1 MiB")
        result=optimize(json.loads(raw.decode("utf-8-sig")))
    print(json.dumps(result, allow_nan=False, indent=None if args.worker else 2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError,OSError,RuntimeError,TypeError,KeyError,subprocess.TimeoutExpired) as exc:
        print(str(exc),file=sys.stderr)
        raise SystemExit(2)
