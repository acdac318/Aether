"""Aether PySCF runner. Fixed algorithms, one validated job on stdin, no plugins."""
import json
import math
import os
import re
import sys
import time


def peak_process_mib():
    """Peak resident host memory for this Python process, when exposed by the OS."""
    try:
        if sys.platform == "win32":
            import ctypes
            from ctypes import wintypes

            class Counters(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD),
                            ("peak", ctypes.c_size_t), ("rest", ctypes.c_size_t * 7)]

            counters = Counters()
            counters.cb = ctypes.sizeof(counters)
            current = ctypes.windll.kernel32.GetCurrentProcess
            current.restype = wintypes.HANDLE
            query = ctypes.windll.psapi.GetProcessMemoryInfo
            query.argtypes = (wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD)
            if query(current(), ctypes.byref(counters), counters.cb):
                return counters.peak / 2**20
        elif sys.platform in ("linux", "darwin"):
            import resource
            return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    except (AttributeError, ImportError, OSError):
        pass
    return None

DFT = {"custom-xc": None,"pbe": "PBE", "b3lyp": "B3LYP", "pbe0": "PBE0",
       "wb97x": "WB97X", "cam-b3lyp": "CAM-B3LYP"}
DFT.update({key: key.upper() for key in ("m06", "m06l", "m06-2x", "m06hf", "mn15", "mn15l",
                                          "tpss", "tpssh", "revtpss", "scan", "r2scan", "blyp",
                                          "bp86", "b97", "pbesol")})
DFT["b2plyp"] = "0.53*HF+0.47*B88,0.73*LYP"
CAS = {"casci", "casscf", "nevpt2"}
EOM = {"eom-ee", "eom-ip", "eom-ea"}
OPEN_POST = {"mp2","scs-mp2","sos-mp2","ccsd","ccsd(t)","eom-ee"}
POST = OPEN_POST | {"mp2", "ccsd", "ccsd(t)", "b2plyp", "rpa"} | EOM | CAS
BASIS = {"3-21g", "aug-cc-pvqz", "def2-qzvpp", "sto-3g", "6-31g", "cc-pvdz", "cc-pvtz", "def2-svp",
         "def2-tzvp", "def2-tzvpp", "def2-qzvp", "6-31g*", "6-31g**", "6-31+g*", "6-31++g**",
         "6-311g**", "6-311++g**", "aug-cc-pvdz", "aug-cc-pvtz", "cc-pvqz", "def2-svpd",
         "def2-tzvpd", "def2-tzvppd", "ano-rcc", "crenbl"}
ALL_ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La "
            "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
            "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()
# PySCF's built-in def2 orbital and potential tables, checked during execution.
ELEMENTS = ALL_ELEMENTS[:86]
CORE = {el: (28 if z <= 54 else 46 if z <= 57 else 60)
        for z, el in enumerate(ELEMENTS, 1) if 37 <= z <= 57 or 72 <= z <= 86}
DEFAULTS = dict(functional="",ri=False, sgx=False, x2c=False, ecp="none",
                device="cpu", aetherSCF="off", adaptiveSCF=False, autoRI=False, analyticGradient=False,
                frozen=0, grid=3, roots=5, maxCycle=100, convTol=1e-9,
                levelShift=0., damping=0., newton=False, solvent="none",
                epsilon=78.3553, optSteps=60, customBases={}, basisMap={}, ecpMap={}, masses=[], numericalHessian=False,
                activeElectrons=2, activeOrbitals=2, activeIndices=[], stateWeights=[], stability="none",
                integrals="conventional", guess="minao", autoNewton=False, diisSpace=8, spinSeed=[], swapAlpha=[], swapBeta=[], soc=False, sameSpin=1/3, oppositeSpin=1.2)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x, low, high, integer=False):
    return (type(x) is int or (not integer and type(x) is float)) and low <= x <= high


def validate_basis_library(library):
    import re
    require(isinstance(library,dict) and len(library)<=64 and len(json.dumps(library))<=1048576,"Invalid basis library size")
    for name,items in library.items():
        require(isinstance(name,str) and re.fullmatch(r"custom-[a-z0-9][a-z0-9-]{0,39}",name) and
                isinstance(items,dict) and 0<len(items)<=103, "Invalid custom basis ID or elements")
        for el,shells in items.items():
            require(el in ALL_ELEMENTS and isinstance(shells,list) and 1<=len(shells)<=128, "Invalid basis element")
            count=0
            for shell in shells:
                require(isinstance(shell,list) and 2<=len(shell)<=129 and number(shell[0],0,6,True), "Invalid spherical shell")
                rows=shell[1:]
                count+=len(rows)
                require(count<=1000 and all(isinstance(row,list) and 2<=len(row)<=13 and len(row)==len(rows[0]) and
                        number(row[0],1e-12,1e12) and all(number(c,-1e12,1e12) for c in row[1:]) for row in rows),
                        "Invalid Gaussian exponent or coefficient")
                require(all(any(row[k] for row in rows) for k in range(1,len(rows[0]))),"Empty contraction")


def atom_settings(spec, o):
    """Only built-in names and numerical ECP arrays. No file or expression parsers."""
    atoms = spec["atoms"]
    keys = {a["el"] for a in atoms} | {str(i+1) for i in range(len(atoms))}
    for key in ("basisMap", "ecpMap"):
        require(isinstance(o[key], dict) and o[key].keys() <= keys, "Invalid atom key in " + key)
    lib=o["customBases"]
    validate_basis_library(lib)
    require(all(isinstance(b, str) and (b in BASIS or b in lib) for b in o["basisMap"].values()), "Unknown basis override")
    for record in o["ecpMap"].values():
        require(isinstance(record, list) and len(record) == 2 and number(record[0], 2, 102, True)
                and record[0] % 2 == 0 and isinstance(record[1], list) and 1 <= len(record[1]) <= 7,
                "Invalid custom ECP core or channels")
        for i, channel in enumerate(record[1]):
            require(isinstance(channel, list) and len(channel) == 2 and type(channel[0]) is int and
                    channel[0] == i-1 and isinstance(channel[1], list) and len(channel[1]) == 7 and
                    any(channel[1]), "Expected local (-1), then s,p,... and 7 radial power arrays")
            for rows in channel[1]:
                require(isinstance(rows, list) and len(rows) <= 50 and all(
                    isinstance(pair, list) and len(pair) == 2 and number(pair[0], 1e-9, 1e10) and
                    number(pair[1], -1e10, 1e10) for pair in rows), "Invalid ECP primitive")
    bases, potentials, cores, kinds = {}, {}, [], set()
    for i, a in enumerate(atoms, 1):
        el = a["el"]
        z, label = ALL_ELEMENTS.index(el)+1, el+str(i)
        b = o["basisMap"].get(str(i), o["basisMap"].get(el, spec["basis"]))
        if b in lib:
            require(el in lib[b],"Missing custom basis for "+el)
            bases[label]=lib[b][el]
        else:
            bases[label]=b
        custom = o["ecpMap"].get(str(i), o["ecpMap"].get(el))
        n = 0
        if custom:
            n, potentials[label] = custom[0], custom
            kinds.add("custom")
        elif b in lib:
            require(z<=36,"Explicit numeric ECP required beyond Kr for user-supplied shells")
        elif b == "crenbl":
            require(z != 2, "No CRENBL helium orbital basis")
            n = next(c for limit, c in [(1,0),(12,2),(30,10),(36,18),(48,28),(54,36),(57,46),
                                        (71,54),(80,60),(86,68),(103,78)] if z <= limit)
            if n:
                potentials[label] = b
                kinds.add("crenbl")
        elif b.startswith("def2-"):
            require(z <= 57 or 72 <= z <= 86, "Choose CRENBL or an available ANO-RCC basis")
            n = CORE.get(el, 0)
            if n:
                potentials[label] = b
                kinds.add("def2")
        else:
            require(z <= 18 or b == "ano-rcc", "Select def2, CRENBL or ANO-RCC for heavy elements")
        require(n < z, "ECP must leave valence electrons")
        cores.append(n)
    kind = "custom" if o["ecpMap"] else "crenbl" if "crenbl" in kinds else "def2" if kinds else "none"
    require(o["ecp"] == kind, "Set ECP to " + kind)
    return bases, potentials, cores


def validate(spec):
    require(isinstance(spec, dict), "Expected one job object")
    cores, memory = spec["cores"], spec["memoryMB"]
    require(number(cores, 1, 1024, True) and number(memory, cores*256, 16777216, True),
            "Invalid memory or core count")
    opt = spec.get("pyscf", {})
    require(isinstance(opt, dict) and opt.keys() <= DEFAULTS.keys(), "Unknown PySCF option")
    o = {**DEFAULTS, **opt}
    require(all(type(x) is bool for x in (o["ri"], o["sgx"], o["x2c"], o["newton"], o["autoNewton"],
                                          o["numericalHessian"], o["adaptiveSCF"], o["autoRI"],
                                          o["analyticGradient"], spec.get("recovered", False))),
            "Expected boolean switches")
    for key, lo, hi in (("frozen", 0, 256), ("grid", 0, 9), ("roots", 1, 160), ("maxCycle", 5, 10000),
                        ("optSteps", 1, 900), ("convTol", 1e-12, 1e-4), ("diisSpace", 2, 32),
                        ("activeElectrons", 1, 2**53-1), ("activeOrbitals", 1, 2**53-1),
                        ("sameSpin", 0, 3), ("oppositeSpin", 0, 3), ("levelShift", 0, 5), ("damping", 0, .95), ("epsilon", 1, 200)):
        require(number(o[key], lo, hi, type(DEFAULTS[key]) is int), "Invalid PySCF option " + key)
    method, task = spec["method"], spec["task"]
    if method == "custom-xc":
        require(isinstance(o["functional"],str), "Expected XC formula")
        formula = o["functional"] = o["functional"].strip().upper()
        require(len(formula)<=92 and formula.count(",")<=1 and all(
            re.fullmatch(r"(?:(?:[0-9](?:\.[0-9]{1,10})?|0?\.[0-9]{1,10})\*)?[A-Z][A-Z0-9_]*", part)
            for part in re.split("[+,]",formula)), "Check LibXC formula and coefficients")
    else:
        require(o["functional"]=="", "XC formula requires custom-xc")
    require(method in {*DFT, *POST, "rhf", "uhf", "rohf", "ghf"} and isinstance(spec["basis"],str) and (spec["basis"] in BASIS or isinstance(o["customBases"],dict) and spec["basis"] in o["customBases"]),
            "Unsupported method or basis")
    require(task in ("sp", "opt", "freq", "optfreq", "tda", "tddft"), "Unsupported task")
    require(o["solvent"] in ("none", "ddcosmo"), "Unsupported solvent model")
    atoms = spec["atoms"]
    require(isinstance(atoms, list) and 1 <= len(atoms) <= 4096, "Invalid molecule size")
    require(task not in ("opt", "freq", "optfreq") or len(atoms) > 1, "Need at least two atoms")
    require(number(spec["charge"], -512, 512, True) and number(spec["multiplicity"], 1, 1024, True),
            "Invalid charge or multiplicity")
    electrons, spin, points, ecp_electrons = -spec["charge"], spec["multiplicity"]-1, {}, 0
    for atom in atoms:
        require(isinstance(atom, dict) and atom.get("el") in ALL_ELEMENTS, "Unsupported element")
        z = ALL_ELEMENTS.index(atom["el"])+1
        xyz = tuple(atom[k] for k in "xyz")
        require(all(number(v, -10000, 10000) for v in xyz), "Invalid coordinates")
        i,j,k = (math.floor(v*10) for v in xyz)
        for a in (i-1,i,i+1):
            for b in (j-1,j,j+1):
                for c in (k-1,k,k+1):
                    require(all(math.dist(xyz,v)>=.1 for v in points.get((a,b,c),())), "Invalid coordinates")
        electrons += z
        points.setdefault((i,j,k),[]).append(xyz)
    ecp_electrons = sum(atom_settings(spec, o)[2])
    electrons -= ecp_electrons
    require(not ecp_electrons or task in ("sp", "opt") and method not in POST - OPEN_POST and method not in EOM,
            "Unsupported ECP method or task")
    require(not o["x2c"] or (not ecp_electrons and task == "sp" and method not in POST
                             and o["solvent"] == "none"),
            "Spin-free X2C requires an all-electron HF/DFT vacuum single point")
    require(not o["sgx"] or (method in ("rhf", "uhf", "pbe0", "b3lyp") and task == "sp"
                             and not (o["ri"] or o["newton"] or o["autoNewton"] or spec.get("recovered"))),
            "DF-J/SGX-K requires RHF, UHF, PBE0 or B3LYP single point without DF or Newton")
    require(electrons > 0 and spin <= electrons and (electrons-spin) % 2 == 0,
            "Inconsistent electron number and multiplicity")
    require(not spin or method in {"uhf","rohf","ghf"} | CAS | OPEN_POST | (DFT.keys()-POST), "Incompatible open-shell method")
    require(type(o["soc"]) is bool and (not o["soc"] or method=="ghf" and o["ecp"]=="crenbl"),
            "SOC requires GHF and a CRENBL ECP containing spin-orbit channels")
    require(method!="ghf" or task=="sp" and o["solvent"]=="none" and o["guess"]=="minao" and
            not (o["x2c"] or o["ri"] or o["autoNewton"] or o["newton"] or spec.get("recovered")),
            "GHF requires a conventional vacuum single point with MINAO and no Newton")
    require(method not in POST or task == "sp" or task=="opt" and method in ("mp2","ccsd","casscf") and not o["ri"],
            "Correlated optimization requires conventional MP2, CCSD or CASSCF")
    require(method not in OPEN_POST or (electrons-spin)//2 > o["frozen"], "Insufficient active occupied orbitals")
    require(not spin or not o["ri"] or method not in OPEN_POST-{"mp2"}, "Use conventional open-shell integrals")
    require(method != "rohf" or task in ("sp", "opt"), "ROHF supports single points and optimization")
    require(not o["frozen"] or method in POST - CAS - {"rpa"} and o["frozen"] < electrons//2,
            "Frozen orbitals require a correlated job and at least one active occupied orbital")
    require(task not in ("tda", "tddft") or spin or method != "uhf",
            "Use RHF for closed-shell response")
    freq = task in ("freq", "optfreq")
    require(o["solvent"] == "none" or (method not in POST and (task in ("opt","sp") or task in ("tda","tddft") and not spin and not o["ri"] or freq and o["numericalHessian"])),
            "Select numerical Hessian for ddCOSMO frequencies")
    require(not o["numericalHessian"] or freq, "Numerical Hessian requires frequencies")
    for key in ("spinSeed", "masses", "activeIndices", "stateWeights", "swapAlpha", "swapBeta"):
        require(isinstance(o[key], list), "Expected array: " + key)
    require(not o["masses"] or freq and len(o["masses"]) == len(atoms) and
            all(number(v, 0, 350) and (v == 0 or v >= .5) for v in o["masses"]), "Invalid isotopic masses")
    require(o["guess"] in ("minao","atom","hcore","huckel","sap"), "Unsupported initial guess")
    require(o["stability"] in ("none","internal","both") and (o["stability"] == "none" or
            task in ("sp","opt","optfreq") and method in {"rhf","uhf","rohf"} | (DFT.keys()-POST) and not o["sgx"] and
            o["solvent"] == "none" and (o["stability"] != "both" or method in ("rhf","uhf"))),
            "Stability requires vacuum HF/DFT single point, both tests require RHF/UHF")
    if o["spinSeed"] or o["swapAlpha"] or o["swapBeta"]:
        require(task == "sp" and method in {"uhf"} | (DFT.keys()-POST), "Use UHF or DFT for spin seeds")
        require(not (o["swapAlpha"] or o["swapBeta"]) or not (o["newton"] or o["autoNewton"] or
                spec.get("recovered") or o["sgx"]), "Disable Newton, SGX and recovery for MOM")
        require(not o["spinSeed"] or not (o["swapAlpha"] or o["swapBeta"]) and len(o["spinSeed"]) == len(atoms)
                and all(number(x,-1,1) for x in o["spinSeed"]), "Invalid atomic spin seed")
        for key, count in (("swapAlpha",(electrons+spin)//2), ("swapBeta",(electrons-spin)//2)):
            require(not o[key] or len(o[key]) == 2 and number(o[key][0],1,count,True) and
                    number(o[key][1],count+1,16384,True), "Swap requires [occupied,virtual] (1-based)")
    if o["stateWeights"]:
        require(method=="casscf" and spin==0, "State averaging requires singlet CASSCF")
        _cas()["weights"](o["stateWeights"])
    if method in CAS:
        n, a = o["activeElectrons"], o["activeOrbitals"]
        idx = o["activeIndices"]
        _cas()["estimate"](a,n,spin,memory,mode=method,roots=len(o["stateWeights"]) or 1)
        require(spin <= n <= electrons and (n-spin)%2 == 0 and n+spin <= 2*a and
                (not idx or len(idx) == a and all(number(i,1,2**53-1,True) for i in idx) and len(set(idx)) == a),
                "Check active electrons, orbitals, spin and 1-based orbital indices")
    else:
        require(not o["activeIndices"], "Active indices require CASSCF or NEVPT2")
    require(not o["ri"] or method not in CAS | EOM | {"rpa","b2plyp"}, "Disable RI for this method")
    require(o["device"] in ("cpu","auto","gpu"), "Unknown SCF device")
    standard = method in {"rhf","uhf"} | (DFT.keys()-POST)
    require(not o["autoRI"] or ((standard or method=="mp2" and task=="sp") and
            not (o["ri"] or o["sgx"] or o["x2c"] or o["solvent"]!="none")),
            "Auto RI requires vacuum HF/DFT or MP2 single point without explicit integral settings")
    require(o["integrals"] in ("conventional","fitted"),"Unknown integral route")
    require(o["integrals"]=="conventional" or not (o["ri"] or o["sgx"] or o["autoRI"]),"Choose one integral approximation")
    require(o["aetherSCF"] in ("off","auto","verify","search","koopman"),"Unknown Aether SCF mode")
    if o["aetherSCF"]!="off":
        require((standard or method in OPEN_POST) and task in ("sp","opt","freq","optfreq","tda","tddft") and
                method not in ("ghf","rohf") and o["device"]=="cpu" and o["solvent"]=="none" and
                not (o["levelShift"] or o["damping"] or o["sgx"] or o["x2c"] or o["newton"] or
                     o["autoNewton"] or o["adaptiveSCF"] or o["swapAlpha"] or o["swapBeta"] or
                     spec.get("recovered") or spec.get("autoRetry")),
                "Use CPU HF/DFT/MP2/CCSD in vacuum without manual SCF controls or automatic retry")
        require(o["aetherSCF"]!="search" or (task=="sp" and not o["spinSeed"] and memory>=512),
                "Aether search requires a single point, 512 MiB and no prescribed spin seed")
    require(not o["adaptiveSCF"] or (not (o["newton"] or o["autoNewton"] or o["sgx"] or
            o["swapAlpha"] or o["swapBeta"] or method=="ghf") and o["solvent"]=="none"),
            "Adaptive SCF requires vacuum, no MOM, SGX, GHF or other Newton switch")
    require(not o["analyticGradient"] or (task=="sp" and not (o["x2c"] or o["sgx"]) and
            (standard or method=="rohf" or method in {"mp2","ccsd","casscf"} and not (o["ri"] or o["autoRI"]))),
            "Analytic gradient requires HF/DFT or conventional MP2/CCSD/CASSCF single point")
    if o["device"]!="cpu":
        require(task=="sp" and (standard or method=="mp2") and o["solvent"]=="none" and
                not (o["newton"] or o["autoNewton"] or o["adaptiveSCF"] or o["sgx"] or o["x2c"] or
                     o["spinSeed"] or o["swapAlpha"] or o["swapBeta"] or spec.get("recovered")),
                "GPU SCF requires vacuum RHF/UHF, DFT or MP2 single point without custom SCF strategies")
    if spec.get("recovered"):
        o.update(newton=True, adaptiveSCF=False, maxCycle=max(200, o["maxCycle"]))
    return o


def geometry(mol):
    return [dict(el=mol.atom_pure_symbol(i), x=float(x), y=float(y), z=float(z))
            for i, (x, y, z) in enumerate(mol.atom_coords(unit="Angstrom"))]


def gradient_driver(target):
    if getattr(target, "_aether_active_result", {}).get("stateWeights"):
        # Stationary derivative of the weighted objective, using the
        # state-averaged 1- and 2-RDM. No state-specific response here.
        from pyscf.grad.casscf import Gradients
        return Gradients(target)
    return target.nuc_grad_method()


def optimize(mol, solve, max_steps, assets=None, correlated=None):
    """Minimize E(R) in Cartesian bohr. Record only accepted BFGS steps."""
    import numpy as np
    from scipy.optimize import minimize

    last = {}
    trajectory = []

    core = getattr(solve, "fitted", None)
    if core and correlated is None:
        started = time.perf_counter()
        def note(step, energy, grad):
            if mol.verbose:
                print("Aether BFGS step %d E=%.12f max|gradient|=%.4g Ha/Bohr" % (step, energy, np.max(abs(grad))), flush=True)
        try:
            mf, energy, grad, surface, path = core.optimise(solve.build(mol), maxiter=max_steps, callback=note)
        except (RuntimeError, np.linalg.LinAlgError) as error:
            print("Conventional integrals take over the optimization. "+str(error), flush=True)
            solve.fitted = None
        else:
            trajectory += [dict(atoms=geometry(mol.set_geom_(x, unit="Bohr", inplace=False)), energy=float(e)) for x, e in path]
            solve.record(mf, surface.field, time.perf_counter()-started, surface)
            if assets:
                assets.save(mf, len(trajectory)-1, np.asarray(grad).ravel())
            return mf, trajectory, float(np.max(abs(grad))), mf

    def evaluate(x):
        if not np.array_equal(last.get("x"), x):
            m = mol.set_geom_(x.reshape(-1, 3), unit="Bohr", inplace=False)
            old_dm = last["mf"].make_rdm1() if last else None
            mf, _ = solve(m, old_dm)
            target = correlated(mf) if correlated else mf
            grad = gradient_driver(target)
            if hasattr(grad, "grid_response"):
                grad.grid_response = True
            derivative = grad.kernel().ravel()
            require(np.isfinite(derivative).all(), "Nonfinite analytical gradient")
            last.update(x=x.copy(), mf=mf, grad=derivative, target=target)
        return float(last["target"].e_tot), last["grad"]

    def accept(x):
        energy, grad = evaluate(x)
        trajectory.append(dict(atoms=geometry(last["mf"].mol), energy=energy))
        if assets:
            assets.save(last["mf"], len(trajectory)-1, grad)
        if mol.verbose:
            print("Aether BFGS step %d E=%.12f max|gradient|=%.4g Ha/Bohr" %
                  (len(trajectory)-1, energy, np.max(abs(grad))), flush=True)

    x0 = mol.atom_coords().ravel()
    accept(x0)
    result = minimize(evaluate, x0, jac=True, method="BFGS", callback=accept,
                      options=dict(gtol=3e-5, maxiter=max_steps))
    if not result.success:
        raise RuntimeError("Geometry optimization did not converge: " + str(result.message))
    evaluate(result.x)
    return last["mf"], trajectory, float(np.max(abs(last["grad"]))), last["target"]


def vibration(mf, o, solve, assets=None):
    import numpy as np
    from pyscf.hessian.thermo import harmonic_analysis

    started = time.perf_counter()
    def progress(done, total):
        if mf.mol.verbose:
            print("AETHER_STEP freq", done, total, time.perf_counter()-started, time.time_ns()//1_000_000, flush=True)

    if o["numericalHessian"]:
        xyz, dm = mf.mol.atom_coords(), mf.make_rdm1()
        progress(0, xyz.size)
        step = .001
        def derivative(x):
            m = mf.mol.set_geom_(x, unit="Bohr", inplace=False)
            grad = solve(m, dm)[0].nuc_grad_method()
            if hasattr(grad, "grid_response"):
                grad.grid_response = True
            return grad.kernel().ravel()
        rows = []
        for idx in range(xyz.size):
            delta = np.zeros_like(xyz)
            delta.flat[idx] = step
            rows.append((derivative(xyz+delta)-derivative(xyz-delta))/(2*step))
            progress(idx+1, xyz.size)
        raw = np.asarray(rows)
        hess = ((raw+raw.T)*.5).reshape(mf.mol.natm,3,mf.mol.natm,3).transpose(0,2,1,3)
    elif id(mf) in getattr(solve, "fields", {}):
        if mf.mol.verbose:
            print("AETHER_STEP hessian analytic", flush=True)
        progress(0, 2)
        hess = solve.fitted.hessian(mf, solve.fields[id(mf)])
        progress(1, 2)
    else:
        if mf.mol.verbose:
            print("AETHER_STEP hessian analytic", flush=True)
        progress(0, 2)
        solver = mf.Hessian()
        if o["ri"] and hasattr(solver, "auxbasis_response"):
            solver.auxbasis_response = 2
        hess = solver.kernel()
        progress(1, 2)
    require(np.isfinite(hess).all(), "Nonfinite Hessian")
    if assets and assets.extended:
        assets.extra({"hessian":hess})
    masses = mf.mol.atom_mass_list(isotope_avg=True)
    if o["masses"]:
        masses = np.where(o["masses"], o["masses"], masses)
    vib = harmonic_analysis(mf.mol, hess, imaginary_freq=False, mass=masses)
    if not o["numericalHessian"]:
        progress(2, 2)
    modes = []
    for freq, vector, mass in zip(vib["freq_wavenumber"], vib["norm_mode"], vib["reduced_mass"]):
        vector = vector.ravel()
        modes.append(dict(frequency=float(freq), reducedMass=float(mass),
                          displacements=(vector / np.linalg.norm(vector)).tolist()))
    return dict(modes=modes, frequencies=[mode["frequency"] for mode in modes],
                masses=masses.tolist(), numericalHessian=o["numericalHessian"])


def excited(mf, method, task, roots, assets=None, core=None, field=None):
    import numpy as np
    from pyscf.data.nist import HARTREE2EV

    unrestricted = np.ndim(mf.mo_occ)==2
    channels = mf.mo_occ if unrestricted else [mf.mo_occ]
    size = sum(int(np.count_nonzero(c))*(len(c)-int(np.count_nonzero(c))) for c in channels)
    require(size > 0, "No occupied-to-virtual excitations in this basis")
    if field is not None and not (assets and assets.extended) and core.response_fits(mf, field):
        r = core.excite(mf, field, min(roots, size), task == "tda")
        require(len(r["energy"]) == min(roots, size) and np.all(r["energy"] > 0), "Excited-state eigenproblem did not converge to positive roots")
        return [dict(state=i+1, transitionDipoleAU=r["dipole"][i].tolist(), energyEV=float(e), wavelengthNM=float(1239.841984332/e), oscillatorStrength=float(f))
                for i, (e, f) in enumerate(zip(r["energy"], r["strength"]))]
    td = mf.TDA() if task == "tda" else (mf.TDHF() if method in ("rhf","uhf") else mf.TDDFT())
    td.nstates = min(roots, size)
    if not unrestricted:
        td.singlet = True
    td.kernel()
    if not np.all(td.converged) or len(td.e) < td.nstates or np.any(td.e <= 0):
        raise RuntimeError("Excited-state eigenproblem did not converge to positive roots")
    strengths = td.oscillator_strength(gauge="length")
    dipoles = td.transition_dipole()
    if assets and assets.extended:
        for i,(x,y) in enumerate(td.xy[:td.nstates]):
            arrays={}
            for k,block in (("X",x),("Y",y)):
                for channel,v in enumerate(block if unrestricted and isinstance(block,(list,tuple)) else [block]):
                    if np.ndim(v)==2:
                        arrays[f"response/root{i+1}/{k}{channel}"]=v
                        if k=="X":
                            u,w,vh=np.linalg.svd(v,full_matrices=False)
                            arrays[f"response/root{i+1}/singular{channel}"]=w
                            arrays[f"response/root{i+1}/hole{channel}"]=u
                            arrays[f"response/root{i+1}/particle{channel}"]=vh.T
            if arrays:
                assets.extra(arrays)
    return [dict(state=i+1, transitionDipoleAU=np.asarray(dipoles[i]).tolist(), energyEV=float(e), wavelengthNM=float(1239.841984332/e),
                 oscillatorStrength=float(f)) for i, (e, f) in
            enumerate(zip(td.e[:td.nstates]*HARTREE2EV, strengths))]


def _cas():
    import runpy
    from pathlib import Path
    return runpy.run_path(str(Path(__file__).with_name('cas_resources.py')))


def active_space(mf, method, o, assets=None, solved=None):
    from pyscf import mrpt
    import numpy as np
    if solved is None:
        mc,row=_cas()["solve"](mf,o["activeOrbitals"],o["activeElectrons"],o["activeIndices"],
                     mode=method,conv_tol=o["convTol"],max_cycle=o["maxCycle"],state_weights=o["stateWeights"])
        mc._aether_active_result=row
    else:
        mc=solved
        row=mc._aether_active_result
    if assets and assets.extended:
        rdm,gamma=mc.fcisolver.make_rdm12(mc.ci,mc.ncas,mc.nelecas)
        _,rot=np.linalg.eigh(rdm)
        assets.extra({"post/ci":np.asarray(mc.ci),"post/activeRDM1":rdm,"post/mo":mc.mo_coeff,
                      "post/natural":mc.mo_coeff[:,mc.ncore:mc.ncore+mc.ncas]@rot[:,::-1],
                      "post/activeRDM2":gamma})
    if method=="nevpt2":
        row["correction"]=float(mrpt.NEVPT(mc).kernel())
    return float(mc.e_tot)+row['correction'],row,mc


def eom_states(corr, method, roots, unrestricted=False):
    import numpy as np
    from pyscf.data.nist import HARTREE2EV
    if unrestricted:
        require(method=="eom-ee", "Only spin-conserving EOM-EE is supported for UCCSD")
        from pyscf.cc import eom_uccsd
        factory = getattr(eom_uccsd,"EOMEESpinKeep",None)
        require(factory is not None, "Installed PySCF lacks spin-conserving EOM-EE-UCCSD")
        solver = factory(corr)
        size = int(solver.vector_size())
        require(roots<=size, "Requested more roots than the spin-conserving EOM space")
        require(8*size*(2*roots+6)<corr.max_memory*1e6, "EOM root vectors exceed configured memory")
        solver.conv_tol = min(1e-10,solver.conv_tol)
        eris = corr.ao2mo()
        imds = solver.make_imds(eris)
        ev, vectors = solver.kernel(nroots=roots,eris=eris,imds=imds)
        energies = np.atleast_1d(ev)
        converged = np.atleast_1d(solver.converged)
        require(energies.shape==converged.shape==(roots,) and np.all(converged) and
                np.isrealobj(energies) and np.isfinite(energies).all(),"Incomplete, unconverged or complex EOM-EE-UCCSD roots")
        vectors = np.atleast_2d(vectors)
        require(vectors.shape==(roots,size) and np.isfinite(vectors).all(),"Invalid EOM vectors")
        residuals = []
        for value,vector in zip(energies,vectors):
            norm = np.linalg.norm(vector)
            require(norm>0, "Empty EOM eigenvector")
            residual = float(np.linalg.norm(solver.matvec(vector,imds)-value*vector)/norm)
            require(residual<=5e-5, "EOM right-vector residual exceeds 5e-5 Ha")
            residuals.append(residual)
        return dict(branch=method,sector="spin-conserving",reference="UCCSD",deltaMs=0,
                    deltaEV=(energies*HARTREE2EV).tolist(),residualHa=residuals)
    solver = {"eom-ee":corr.EOMEESinglet, "eom-ip":corr.EOMIP, "eom-ea":corr.EOMEA}[method]()
    n = min(roots, solver.vector_size())
    energies = np.atleast_1d(solver.kernel(nroots=n)[0])
    require(len(energies)==n and np.all(solver.converged) and np.isrealobj(energies) and
            np.isfinite(energies).all(), "Unconverged or complex EOM roots")
    return dict(branch=method, deltaEV=(energies*HARTREE2EV).tolist())


def run(spec, *, verbose=4, assets=None):
    o = validate(spec)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[name] = str(spec["cores"])

    import numpy as np
    from pyscf import __version__, dft, gto, lib, scf

    lib.num_threads(spec["cores"])
    method, task, basis = spec["method"], spec["task"], spec["basis"]
    spin = spec["multiplicity"]-1
    ghf = method=="ghf"
    rohf = method=="rohf" or method in CAS and spin>0
    unrestricted = method == "uhf" or method in OPEN_POST and spin>0 or method in DFT and bool(spin or o["spinSeed"] or o["swapAlpha"] or o["swapBeta"])
    bases, ecp, expected = atom_settings(spec, o)
    mol = gto.M(atom=[(key, (a["x"], a["y"], a["z"])) for key,a in zip(bases,spec["atoms"])],
                charge=spec["charge"], spin=spin, unit="Angstrom",
                basis=bases, ecp=ecp, max_memory=spec["memoryMB"], verbose=verbose)
    removed = [int(mol.atom_nelec_core(i)) for i in range(mol.natm)]
    require(removed == expected, "Installed ECP core differs from the requested policy")
    require(mol.nelectron + sum(removed) == sum(ALL_ELEMENTS.index(a["el"])+1
                                               for a in spec["atoms"]) - spec["charge"],
            "Effective electron count does not match the molecular charge")
    require(mol.nelec[0] <= mol.nao_nr(), "Too many electrons for this basis")
    if method in CAS:
        require((mol.nelectron-o["activeElectrons"])//2+o["activeOrbitals"]<=mol.nao_nr() and
                max(o["activeIndices"],default=0)<=mol.nao_nr(), "Active space exceeds available MOs")
        _cas()["estimate"](o["activeOrbitals"],o["activeElectrons"],spin,mol.max_memory,
                           roots=len(o["stateWeights"]) or 1,mode=method,nao=mol.nao_nr())
    require(mol.nao_nr()*(2 if unrestricted or ghf else 1) <= 16384, "Too many orbital levels")
    channels = 2 if unrestricted or ghf else 1
    # Workspace allowance for the SCF solver. Correlation tensors can cost far more.
    matrices=24
    if o['aetherSCF']!='off':
        matrices+=4*o['diisSpace']+10
        if o['aetherSCF']=='koopman':
            matrices+=4*min(8,o['diisSpace'])+8
        if o['aetherSCF']=='search':
            matrices*=2
    min_mib = mol.nao_nr()**2 * 8 * matrices * channels / 2**20
    require(min_mib <= spec["memoryMB"], f"Insufficient RAM for orbital matrices. Allow roughly {min_mib:.0f} MiB. Increase memory, reduce the basis or move to a larger node.")
    if o["soc"]:
        require(all(b=="crenbl" for b in ecp.values()) and mol.has_ecp_soc()
                and all(any(len(r)==3 and r[2]!=0 for _,ch in e[1] for rows in ch for r in rows)
                        for e in mol._ecp.values()) and np.linalg.norm(mol.intor("ECPso"))>1e-12,
                "Each ECP must contain CRENBL spin-orbit terms and give a nonzero SOC operator")
    extra = {}
    nao = mol.nao_nr()
    # Size of the eightfold packed, real AO tensor. Direct SCF can avoid
    # storing it, so this is a routing heuristic, not a memory requirement.
    pairs = nao*(nao+1)//2
    packed_mb = pairs*(pairs+1)*4/1e6
    if o["autoRI"]:
        o["ri"] = nao >= 80 or packed_mb > .4*spec["memoryMB"]
    execution = dict(device="cpu", requested=o["device"], nao=nao, packedMB=packed_mb,
                     autoRI=o["autoRI"], stages=[], scfCalls=0)
    extra["execution"] = execution
    scf_cycles = 0

    def step(energy):
        nonlocal scf_cycles
        scf_cycles += 1
        if verbose:
            print("AETHER_STEP scf", scf_cycles, float(energy), flush=True)

    from pathlib import Path
    import runpy
    StageAudit=runpy.run_path(str(Path(__file__).with_name("scf_control.py")))["StageAudit"]
    # Only use the grid cache with ordinary fixed-geometry PySCF KS stages.
    # The Aether controller already has its own stage-local AO cache.
    cache_ks = (o["aetherSCF"]=="off" and method in DFT and method not in ("custom-xc","b2plyp")
                and o["device"]!="gpu" and o["solvent"]=="none"
                and not (o["sgx"] or o["x2c"] or o["newton"] or o["swapAlpha"] or o["swapBeta"]))
    if o["aetherSCF"]!="off" or cache_ks:
        from pathlib import Path
        import runpy
        ae=runpy.run_path(str(Path(__file__).with_name('aether_scf.py')))
    if o["aetherSCF"]!="off":
        memory=ae["PathMemory"]() if task in ('opt','optfreq') else None
        precision='reference' if method in POST else 'response' if task!='sp' or o['analyticGradient'] else 'energy'
    # Shared fitted core: same model, functional and grid, large fitting set. Whatever it does not cover keeps PySCF's route.
    plain = o["integrals"]=="fitted" and o["aetherSCF"]=="off" and o["device"]!="gpu" and o["solvent"]=="none" and not ghf and not rohf and not (
        o["x2c"] or o["newton"] or o["adaptiveSCF"] or o["levelShift"] or o["damping"] or o["spinSeed"] or
        o["swapAlpha"] or o["swapBeta"] or o["stability"]!="none" or spec.get("recovered")) and (method not in POST or method in ("mp2","scs-mp2","sos-mp2") and task=="sp" and not o["analyticGradient"])
    fitted = None
    if plain:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import fitted
        sys.path.pop(0)

    def build(m):
        mf = (dft.UKS(m) if unrestricted else dft.RKS(m)) if method in DFT else scf.UHF(m) if unrestricted else scf.RHF(m)
        if method in DFT:
            mf.xc = o["functional"] if method=="custom-xc" else DFT[method]
            mf.grids.level = o["grid"]
        mf.chkfile, mf.init_guess, mf.conv_tol, mf.max_cycle = None, o["guess"], o["convTol"], o["maxCycle"]
        return mf

    def record(mf, field, seconds, surface=None):
        solve.fields.clear()
        solve.fields[id(mf)] = field
        execution["fitted"] = dict(fittingFunctions=int(field.coul.q), pairs=len(field.coul.i), tensorMB=field.coul.b.nbytes/1e6,
                                   storage=str(field.coul.b.dtype), nativeKernels=fitted.native_library is not None,
                                   cheapPoints=surface.calls if surface else 0, accuratePoints=surface.checks if surface else 1)
        execution["scfCalls"] += surface.calls+surface.checks if surface else 1
        execution["stages"].append(dict(name="Fitted SCF", cycles=surface.cycles if surface else int(mf.cycles), seconds=seconds,
                                        energyHa=float(mf.e_tot), converged=True))

    def solve(m, dm=None):
        if solve.fitted:
            start = time.perf_counter()
            try:
                mf, field = fitted.solve(build(m), dm, tol=min(1e-5, 1e2*o["convTol"]**.75), cycles=o["maxCycle"], virtuals=method in POST or task in ("tda","tddft"))
            except (RuntimeError, np.linalg.LinAlgError) as error:
                print("Conventional integrals take over the SCF. "+str(error), flush=True)
            else:
                record(mf, field, time.perf_counter()-start)
                for energy in field.trace:
                    step(energy)
                return mf, list(field.trace)
        if ghf:
            mf = scf.GHF(m)
            mf.with_soc = o["soc"]
        elif method in DFT:
            mf = dft.UKS(m) if unrestricted else dft.RKS(m)
            mf.xc = o["functional"] if method == "custom-xc" else DFT[method]
            if method == "custom-xc":
                # Resolve the entire expression before the first SCF iteration.
                dft.libxc.parse_xc(mf.xc)
            mf.grids.level = o["grid"]
        else:
            mf = scf.UHF(m) if unrestricted else scf.ROHF(m) if rohf else scf.RHF(m)
        # This worker never consumes PySCF's temporary HDF5 iteration dumps.
        # Explicit Aether restarts use wave_asset independently, including
        # one snapshot per accepted optimization step.
        mf.chkfile = None
        if o["x2c"]:
            mf = mf.sfx2c1e()
        if o["sgx"]:
            from pyscf import sgx
            mf = sgx.sgx_fit(mf, pjs=True)
            require(mf.with_df.dfj and mf.with_df.optk, "SGX implementation lacks DF-J/P-junction screening")
        elif o["ri"]:
            mf = mf.density_fit()
        if o["solvent"] == "ddcosmo":
            from pyscf import solvent
            mf = solvent.ddCOSMO(mf)
            mf.with_solvent.eps = o["epsilon"]
        # Correlation energies depend on orbital response. Keep SCF noise below line-search changes.
        mf.conv_tol = min(o["convTol"],1e-11) if task=="opt" and method in POST else o["convTol"]
        if task=="opt" and method in POST:
            mf.conv_tol_grad=1e-8
        mf.init_guess = o["guess"]
        mf.diis_space = o["diisSpace"]
        mf.max_cycle = o["maxCycle"]
        mf.level_shift = o["levelShift"]
        mf.damp = o["damping"]
        if mf.damp:
            mf.diis_start_cycle = 3
        if o["spinSeed"]:
            base = np.sum(mf.get_init_guess(key=o["guess"]),axis=0)
            weights = np.zeros(m.nao_nr())
            for sign, (_,_,i,j) in zip(o["spinSeed"],m.aoslice_by_atom()):
                weights[i:j] = sign
            s = mf.get_ovlp()
            dm = []
            for direction, count in zip((1,-1),m.nelec):
                w = np.sqrt(1 + direction*.85*weights)
                seed = w[:,None]*base*w[None,:]
                dm.append(seed*count/np.einsum("ij,ji",seed,s))
            dm = np.asarray(dm)
        if o["swapAlpha"] or o["swapBeta"]:
            mf.kernel()
            require(mf.converged, "MOM reference did not converge")
            occ = np.array(mf.mo_occ)
            for k, swap in enumerate((o["swapAlpha"],o["swapBeta"])):
                if swap:
                    i,j = (i-1 for i in swap)
                    require(j < len(occ[k]) and occ[k,i] == 1 and occ[k,j] == 0,
                            "Selected MOM orbitals are not occupied and virtual")
                    occ[k,i],occ[k,j] = 0,1
            scf.addons.mom_occ_(mf, mf.mo_coeff, occ)
            dm = mf.make_rdm1(mf.mo_coeff, occ)
        history = []
        execution["scfCalls"] += 1
        macrocycles = 0

        audit=None
        def capture(env):
            nonlocal macrocycles
            if "imacro" in env:
                macrocycles = max(macrocycles,int(env["imacro"])+1)
            if env.get("e_tot") is not None:
                history.append(float(env["e_tot"]))
                if audit is not None:audit.observe(history[-1],env)
                step(history[-1])

        if assets and assets.pending:
            dm = assets.restore(mf)
        if o['aetherSCF']!='off':
            if assets and dm is not None and o['aetherSCF']=='search':
                raise ValueError('Choose a single branch to preserve the restart density')
            mf,history,report=ae["solve"](mf,dm,mode=o['aetherSCF'],target=precision,
                                          cores=spec['cores'],memory=memory)
            for energy in history:
                step(energy)
            stage_info=dict(name='Aether SCF',cycles=report['cycles'],seconds=report['wallSeconds'],
                            energyHa=report['energyHa'],converged=report['converged'])
            execution['stages'].append(stage_info)
            del execution['stages'][:-24]
            earlier=execution.get('aether',{})
            report['trajectoryAlerts']=earlier.get('trajectoryAlerts',0)+int(bool(report['warnings']))
            execution['aether']=report
            if verbose:
                print('Aether SCF',report['cycles'],report['state'],report['warnings'],flush=True)
            if not report['converged']:
                raise RuntimeError('Aether SCF unresolved after '+str(report['cycles'])+' steps, '+report['trace'][-1]['phase'])
            if (task!='sp' or method in POST or o['analyticGradient']) and report['warnings']:
                raise RuntimeError('Verify the electronic state before continuing. '+', '.join(report['warnings']))
            return mf,history
        gpu = False
        if o["device"] != "cpu":
            try:
                import cupy as cp
                import gpu4pyscf
                if cp.cuda.runtime.getDeviceCount() < 1:
                    raise RuntimeError("No CUDA device")
                backend = mf.to_gpu()
                require(type(backend).__module__.startswith("gpu4pyscf."), "SCF conversion failed")
                if o["ri"]:
                    require(getattr(backend,"with_df",None) is not None, "GPU density fitting unavailable")
                if dm is not None:
                    dm = cp.asarray(dm)
                mf, gpu = backend, True
                execution.update(device="gpu",gpu4pyscf=str(getattr(gpu4pyscf,"__version__","unknown")),
                                 cudaDevice=int(cp.cuda.Device().id))
            except Exception as error:
                if o["device"]=="gpu":
                    raise RuntimeError("GPU4PySCF unavailable. Run accuracy.py --probe-gpu. "+type(error).__name__) from error
                execution["fallback"]="GPU setup unavailable: "+type(error).__name__

        def stage(name, initial):
            nonlocal audit
            audit=StageAudit()
            start, first = time.perf_counter(), len(history)
            if verbose:
                print("AETHER_STEP device", execution["device"], execution.get("cudaDevice", -1), flush=True)
            mf.callback = capture
            stats = {}
            if cache_ks and not gpu and name in ("CDIIS","EDIIS"):
                energy = float(ae["grid_kernel"](mf,dm0=initial,cache_stats=stats))
            else:
                energy = float(mf.kernel(dm0=initial))
            if gpu:
                cp.cuda.get_current_stream().synchronize()
            require(np.isfinite(energy), "Nonfinite SCF energy in "+name)
            row = dict(name=name, cycles=macrocycles if name=="AH-Newton" else int(getattr(mf,"cycles",None) or len(history)-first),
                       seconds=time.perf_counter()-start, energyHa=energy, converged=bool(mf.converged), **stats)
            if name in ("CDIIS","EDIIS"):
                check=audit.report(mf.conv_tol,getattr(mf,"conv_tol_grad",None))
                if check is not None:row["callbackAudit"]=check
            execution["stages"].append(row)
            del execution["stages"][:-24]
            if verbose:
                print("Aether SCF stage",name,round(energy,12),"converged" if mf.converged else "limit",flush=True)
            return energy

        if o["newton"]:
            mf = mf.newton()
        if o["adaptiveSCF"]:
            mf.max_cycle = min(20,o["maxCycle"])
        energy = stage("AH-Newton" if o["newton"] else "CDIIS", dm)
        if gpu:
            require(isinstance(mf.mo_coeff, cp.ndarray), "Expected GPU orbital coefficients")
            execution["poolReservedMiB"]=cp.get_default_memory_pool().total_bytes()/2**20
            mf = mf.to_cpu()
            require(abs(float(mf.e_tot)-energy)<1e-8,"GPU to CPU energy mismatch")
        if o["adaptiveSCF"] and not mf.converged:
            # Restart from the last density with energy DIIS. Release the
            # temporary damping and shift before checking the final solution.
            mf.DIIS, mf.diis = scf.diis.EDIIS, True
            mf.diis_start_cycle = 3
            mf.damp, mf.level_shift = max(.18,o["damping"]), max(.15,o["levelShift"])
            mf.max_cycle = min(10,o["maxCycle"])
            stage("EDIIS",mf.make_rdm1())
            mf.DIIS, mf.diis = scf.diis.CDIIS, True
            mf.diis_start_cycle = 3 if o["damping"] else 1
            mf.damp, mf.level_shift = o["damping"], o["levelShift"]
            mf.max_cycle = min(20,o["maxCycle"])
            energy = stage("CDIIS",mf.make_rdm1())
        fallback = (o["autoNewton"] or o["adaptiveSCF"]) and not o["newton"] and not mf.converged
        if fallback:
            dm = mf.make_rdm1()
            mf = mf.newton()
            mf.max_cycle = o["maxCycle"] if o["adaptiveSCF"] else max(50, o["maxCycle"])
            energy = stage("AH-Newton",dm)
            extra["newtonFallback"] = True
        if not mf.converged or not np.isfinite(energy):
            raise RuntimeError("SCF did not converge. Stages: "+", ".join(
                s["name"]+" "+str(s["cycles"]) for s in execution["stages"][-4:]))
        if o["newton"] or fallback:
            mf = mf.undo_soscf()
        if not history or history[-1] != energy:
            history.append(energy)
        return mf, history

    def correlated(mf):
        from pyscf import mp, cc
        # Optimizer energies and derivatives must refer to exactly the same model.
        if method=="casscf":
            return active_space(mf,method,o)[2]
        if method=="mp2":
            solver=mp.MP2(mf,frozen=o["frozen"])
            solver.kernel(with_t2=True)
        else:
            solver=cc.CCSD(mf,frozen=o["frozen"])
            solver.conv_tol=min(o["convTol"],1e-10 if task=="opt" else 1e-8)
            solver.kernel()
            require(solver.converged, "CCSD did not converge")
        require(np.isfinite(solver.e_tot),"Nonfinite correlation energy")
        return solver

    solve.build, solve.record, solve.fields = build, record, {}
    solve.fitted = fitted if fitted and not (assets and assets.pending) and fitted.supported(build(mol)) else None
    opt_solver = None
    if task in ("opt", "optfreq"):
        mf, frames, gradmax, opt_solver = optimize(mol, solve, o["optSteps"], assets, correlated if method in POST else None)
        extra.update(optimizationConverged=True,maxGradientHaBohr=gradmax)
        extra["trajectory"] = frames
        history = [f["energy"] for f in frames]
    else:
        mf, history = solve(mol)
        if assets:
            assets.save(mf, 0)
    ref = energy = float(mf.e_tot)
    if o["stability"] != "none":
        both = o["stability"] == "both"
        _,_,internal,external = mf.stability(internal=True, external=both, return_status=True)
        require(internal is not None and (not both or external is not None), "SCF stability unavailable")
        extra["stability"] = dict(internal=bool(internal), external=bool(external) if both else None)
    if method in CAS:
        energy, extra["activeSpace"], corr = active_space(mf, method, o, assets, opt_solver)
        if opt_solver is None:
            history.append(energy)
    elif method in POST:
        # A count is explicit. Never infer frozen orbitals from element names.
        require(all(o["frozen"] < n < mol.nao_nr() for n in mol.nelec),
                "Correlation requires active occupied and virtual orbitals")
        if method == "rpa":
            from pyscf.gw import rpa
            corr = rpa.RPA(mf)
            corr.kernel()
            energy = float(corr.e_tot)
        elif method in ("mp2","scs-mp2","sos-mp2") and id(mf) in solve.fields and not (assets and assets.extended):
            _, os_part, ss_part = fitted.mp2(mf, o["frozen"])
            ss,oscale=(1.,1.) if method=="mp2" else (0.,1.3) if method=="sos-mp2" else (o["sameSpin"],o["oppositeSpin"])
            energy = ref+ss*ss_part+oscale*os_part
            if method!="mp2":
                extra["diagnostics"]={"sameSpinHa":ss_part,"oppositeSpinHa":os_part,"sameSpinScale":ss,"oppositeSpinScale":oscale}
            corr = None
        elif method in ("mp2","b2plyp","scs-mp2","sos-mp2"):
            from pyscf import mp
            corr = opt_solver or mp.MP2(mf, frozen=o["frozen"])
            if opt_solver is None:
                corr.kernel(with_t2=bool(o["analyticGradient"] or assets and assets.extended))
            if o["ri"]:
                require(getattr(corr,"with_df",None) is not None, "RI-MP2 solver unavailable")
                execution["riMP2"]=True
            energy = ref + float(corr.e_corr) * (.27 if method == "b2plyp" else 1.)
            if method in ("scs-mp2","sos-mp2"):
                ss,oscale=(0.,1.3) if method=="sos-mp2" else (o["sameSpin"],o["oppositeSpin"])
                energy=ref+ss*float(corr.e_corr_ss)+oscale*float(corr.e_corr_os)
                extra["diagnostics"]={"sameSpinHa":float(corr.e_corr_ss),"oppositeSpinHa":float(corr.e_corr_os),
                                      "sameSpinScale":ss,"oppositeSpinScale":oscale}
        else:
            corr = opt_solver or correlated(mf)
            energy = float(corr.e_tot)
            diag=extra["diagnostics"]={}
            def maxabs(x):
                return max((float(np.max(np.abs(block),initial=0.)) for block in (x if isinstance(x,tuple) else [x])), default=0.)
            diag.update(maxT1=maxabs(corr.t1),maxT2=maxabs(corr.t2))
            if not unrestricted:
                diag["t1"]=float(corr.get_t1_diagnostic())
                diag["d1"]=float(corr.get_d1_diagnostic())
            if method == "ccsd(t)":
                diag["triplesHa"]=float(corr.ccsd_t())
                energy += diag["triplesHa"]
            if method in EOM:
                extra["eom"] = eom_states(corr,method,o["roots"],unrestricted)
        if assets and assets.extended:
            for item in ("t1","t2","l1","l2"):
                block=getattr(corr,item,None)
                if block is not None:
                    assets.extra({"post/"+item+str(i):v for i,v in enumerate(block if isinstance(block,(tuple,list)) else [block])})
        require(np.isfinite(energy),"Invalid total energy")
        if task!="opt":
            history.append(energy)
    if task in ("tda", "tddft"):
        extra["excitations"] = excited(mf, method, task, o["roots"], assets, fitted, solve.fields.get(id(mf)))
    if task in ("freq", "optfreq"):
        extra.update(vibration(mf, o, solve, assets))
    if o["analyticGradient"]:
        if id(mf) in solve.fields:
            gradient = fitted.gradient(mf, solve.fields[id(mf)], "accurate")
        else:
            derivative = gradient_driver(corr if method in POST else mf)
            if hasattr(derivative,"grid_response"):
                derivative.grid_response = True
            if o["ri"] and hasattr(derivative,"auxbasis_response"):
                derivative.auxbasis_response = True
            gradient = np.asarray(derivative.kernel())
        require(gradient.shape==(mol.natm,3) and np.isfinite(gradient).all(), "Invalid analytical gradient")
        extra.update(gradientHaBohr=gradient.tolist(),maxGradientHaBohr=float(np.max(abs(gradient))))

    # Orbitals, dipole and populations always describe the SCF reference.
    if unrestricted:
        levels = [dict(energy=float(e), occupation=int(n), spin=s)
                  for i, s in enumerate(("alpha", "beta"))
                  for e, n in zip(mf.mo_energy[i], mf.mo_occ[i])]
        levels.sort(key=lambda item: item["energy"])
    else:
        levels = [dict(energy=float(e), occupation=int(n))
                  for e, n in zip(mf.mo_energy, mf.mo_occ)]
        levels.sort(key=lambda item:item["energy"])
    label = "EOM-EE-UCCSD (dMs=0)" if method=="eom-ee" and unrestricted else method.upper()
    if o["stateWeights"]:
        label = "SA-CASSCF"
    if method in DFT and method != "b2plyp":
        label = ("UKS " if unrestricted else "RKS ") + (o["functional"] or DFT[method])
    task_label = "tdhf" if task == "tddft" and method in ("rhf","uhf") else task
    variants = [f"PySCF {__version__}", f"{label} / {basis}", task_label.upper()]
    if o["basisMap"]:
        variants.append("mixed")
    if ecp:
        variants.append(o["ecp"]+"-ECP")
    if o["x2c"]:
        variants.append("SFX2C-1e")
    if o["sgx"]:
        variants.append("DF-J/SGX-K")
    if o["ri"]:
        variants.append("DF")
    if solve.fields:
        variants.append("fitted")
    if o["frozen"]:
        variants.append(f"frozen={o['frozen']}")
    if o["solvent"] != "none":
        variants.append("ddCOSMO")
    if o["newton"] or extra.get("newtonFallback"):
        variants.append("Newton")
    if o["swapAlpha"] or o["swapBeta"]:
        variants.append("IMOM")
    if ghf:
        if o["soc"]:
            variants.append("SOC")
        dm, n, s = mf.make_rdm1(), mol.nao_nr(), mol.intor_symmetric("int1e_ovlp")
        xy = np.diag((dm[n:,:n] @ s + s @ dm[n:,:n]))
        z = np.diag((dm[:n,:n]-dm[n:,n:]) @ s).real
        vectors = np.stack((xy.real,xy.imag,z),axis=-1)
        extra.update(soc=o["soc"],spinVectors=[vectors[i:j].sum(axis=0).tolist() for _,_,i,j in mol.aoslice_by_atom()])
    if unrestricted:
        dm = mf.make_rdm1()
        spinpop = np.diag((dm[0]-dm[1]) @ mf.get_ovlp())
        extra["spinPopulations"] = [float(sum(spinpop[i:j])) for _,_,i,j in mf.mol.aoslice_by_atom()]
    settings = dict(pyscfVersion=__version__, basis=basis, xc=o["functional"] or DFT.get(method),
                    reference="GHF" if ghf else "ROHF" if rohf else ("U" if unrestricted else "R") + ("KS" if method in DFT else "HF"),
                    integrals="DF-J/SGX-K" if o["sgx"] else "DF" if o["ri"] else "fitted" if solve.fields else "conventional",
                    hamiltonian=o["ecp"]+"-ECP" if ecp else "SFX2C-1e" if o["x2c"] else "nonrelativistic",
                    alpha=None if ghf else int(mol.nelec[0]), beta=None if ghf else int(mol.nelec[1]))
    import hashlib
    extra["effectiveSCFTolerance"]=float(mf.conv_tol)
    extra["basisDigest"]=hashlib.sha256(json.dumps([mol.cart,mol._basis,mol._ecp],sort_keys=True).encode()).hexdigest()
    reference=settings["reference"]+(" "+settings["xc"] if settings["xc"] else "")
    total="CCSD" if method in EOM else label if method in POST else reference
    if unrestricted and method in OPEN_POST:
        total="U"+total
    origins=dict(energy=total,scfEnergy=reference,energies=total if task.startswith("opt") else reference,
                 dipole=reference,charges=reference+" / Mulliken",orbitals=reference,spinSquare=reference)
    if method in POST:
        origins.update(correlationEnergy=total+" minus "+reference)
        if task=="sp":
            origins["energies"]=reference+" iterations, final "+total
    for k in ("stability","spinVectors","spinPopulations"):
        if k in extra: origins[k]=reference
    for k in ("frequencies","trajectory","maxGradientHaBohr","diagnostics"):
        if k in extra: origins[k]=total
    if o["analyticGradient"]:
        origins["gradientHaBohr"]=total+" analytical / CPU"
    if "activeSpace" in extra:
        origins["naturalOccupations"]=("CASCI" if method=="casci" else "SA-CASSCF" if o["stateWeights"] else "CASSCF")+f"({o['activeElectrons']},{o['activeOrbitals']})"
    if "excitations" in extra: origins["excitations"]=task_label.upper()+" / "+reference
    if "eom" in extra: origins["eom"]=label if unrestricted else method.upper()+"-CCSD"
    extra["propertyOrigins"]=origins
    return dict(method=" · ".join(variants), task=task, atoms=geometry(mf.mol),
                electronicSettings=settings, ecp=o["ecp"], ecpElectrons=sum(removed),
                electrons=int(mol.nelectron), sgx=o["sgx"], x2c=o["x2c"],
                energyUnit="Ha", energy=energy, energies=history[-1000:], converged=True,
                scfEnergy=ref, correlationEnergy=energy-ref, orbitals=levels, frozen=o["frozen"],
                spinSquare=float(mf.spin_square()[0]) if unrestricted or ghf else spin*(spin+2)/4,
                dipole=[float(c) for c in mf.dip_moment(verbose=0)], dipoleUnit="D",
                charges=[float(q) for q in mf.mulliken_pop(verbose=0)[1]], **extra)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    if "--pipe" in sys.argv:
        # Keep stdin open on WSL. EOF cancels the job when the owner exits.
        import threading
        spec = json.loads(sys.stdin.buffer.readline())

        def watch_owner():
            os.read(sys.stdin.fileno(), 1)
            os._exit(130)

        threading.Thread(target=watch_owner, daemon=True).start()
    else:
        spec = json.load(sys.stdin.buffer)
    assets = None
    if "--assets" in sys.argv and "--pipe" not in sys.argv:
        from pathlib import Path
        import runpy
        helper = runpy.run_path(str(Path(__file__).resolve().with_name("wave_asset.py")))
        assets = helper["Asset"](spec)
    reply = run(spec, assets=assets)
    peak = peak_process_mib()
    if peak:
        print("AETHER_STEP rss", peak, flush=True)
    print("AETHER_RESULT " + json.dumps(reply, ensure_ascii=True, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
