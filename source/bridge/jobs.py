"""Aether PySCF runner. Fixed algorithms, one validated job on stdin, no plugins."""
import json
import math
import os
import re
import sys
import time
from functools import lru_cache
from inspect import getattr_static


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
                epsilon=78.3553, optSteps=60, optGradientTol=3e-5, customBases={}, basisMap={}, ecpMap={},
                masses=[], massSets=[], numericalHessian=False, hessianSCFGradTol=0., hessianPredict=False,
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
    strict = o["hessianSCFGradTol"]
    require(number(strict,0,1.e-6) and type(o["hessianPredict"]) is bool and
            (not o["hessianPredict"] or strict > 0),
            "Hessian prediction requires an explicit orbital gradient tolerance")
    if strict:
        require(strict >= 1.e-10 and o["numericalHessian"] and method in ("rhf","uhf")
                and o["solvent"]=="none" and o["device"]=="cpu" and o["aetherSCF"]=="off"
                and not any(o[k] for k in ("newton","autoNewton","adaptiveSCF","levelShift",
                                           "damping","x2c","ri","autoRI","sgx"))
                and not (spec.get("autoRetry") or spec.get("recovered")),
                "Use hessianSCFGradTol 1e-10 to 1e-6 with numerical vacuum CPU RHF/UHF and plain CDIIS")
    for key in ("spinSeed", "masses", "activeIndices", "stateWeights", "swapAlpha", "swapBeta"):
        require(isinstance(o[key], list), "Expected array: " + key)
    require(not o["masses"] or freq and len(o["masses"]) == len(atoms) and
            all(number(v, 0, 350) and (v == 0 or v >= .5) for v in o["masses"]), "Invalid isotopic masses")
    sets = o["massSets"]
    require(isinstance(sets,list) and (not sets or freq and len(atoms)>=2 and len(sets)<=256
            and len(sets)*len(atoms)<=65536 and all(
                isinstance(row,list) and len(row)==len(atoms)
                and all(number(x,0,350) and (x==0 or x>=.5) for x in row) for row in sets)),
            "massSets requires up to 256 complete mass arrays for freq or optfreq")
    require(number(o["optGradientTol"],1.e-7,3.e-5)
            and (task in ("opt","optfreq") or o["optGradientTol"]==3.e-5),
            "Use an optimization gradient tolerance between 1e-7 and 3e-5 Ha/bohr")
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
    if vars(target).get("_aether_active_result", {}).get("stateWeights"):
        # Stationary derivative of the weighted objective, using the
        # state-averaged 1- and 2-RDM. No state-specific response here.
        from pyscf.grad.casscf import Gradients
        return Gradients(target)
    return target.nuc_grad_method()


def _run_gradient(gradient, response=None):
    """Keep small conventional MP2 derivative scratch local to this invocation."""
    module = type(gradient).__module__
    if module not in ("pyscf.grad.mp2", "pyscf.grad.ump2"):
        if response is not None:
            raise RuntimeError("Expected a conventional MP2 gradient.")
        return gradient.kernel()

    from types import FunctionType, MethodType
    import numpy as np
    import pyscf

    def bind(fn, **changes):
        # Reuse the installed code, with private bindings. In particular do
        # not replace pyscf.lib.H5TmpFile or the response solver process-wide.
        f = FunctionType(fn.__code__, dict(fn.__globals__, **changes),
                         fn.__name__, fn.__defaults__, fn.__closure__)
        f.__kwdefaults__ = fn.__kwdefaults__
        return f

    fn = getattr(gradient.grad_elec, "__func__", None)
    if not isinstance(fn, FunctionType) or fn.__module__ != module or "grad_elec" in vars(gradient):
        if response is not None:
            raise RuntimeError("Cannot check the MP2 orbital response with this gradient driver.")
        return gradient.kernel()
    changes = {}
    if response is not None:
        solve = fn.__globals__.get("_response_dm1")
        channel = "ucphf" if module.endswith(".ump2") else "cphf"
        if not isinstance(solve, FunctionType) or channel not in solve.__code__.co_names:
            raise RuntimeError("Unsupported MP2 orbital response interface.")
        response.post = gradient.base
        response.pair_maps = _molecular_scf()["_pair_maps"]
        changes["_response_dm1"] = bind(solve, **{channel:response})

    # In this release the only dataset is written once per atom before
    # being read. Keep f8 storage and all contractions exactly as supplied.
    lib = pyscf.lib
    mol = gradient.mol
    spin = (2,) if module.endswith(".ump2") else ()
    shape = (mol.natm, *spin, 3, mol.nao, mol.nao)
    budget = float(gradient.base.max_memory)
    if (pyscf.__version__ == "2.15.1" and fn.__globals__.get("lib") is lib
            and math.prod(shape)*8 <= 1e6*min(16, .04*budget, budget-lib.current_memory()[0])):
        class Scratch:
            def create_dataset(self, name, dims, dtype, *args, **kwargs):
                if name == "vhf1" and dims == shape and dtype == "f8" and not args and not kwargs:
                    try:
                        return np.empty(shape, dtype=dtype)
                    except MemoryError:
                        pass
                self.disk = lib.H5TmpFile()
                return self.disk.create_dataset(name, dims, dtype, *args, **kwargs)

        class LocalLib:
            H5TmpFile = Scratch

            def __getattr__(self, name):
                return getattr(lib, name)

        changes["lib"] = LocalLib()
    if not changes:
        return gradient.kernel()
    gradient.grad_elec = MethodType(bind(fn, **changes), gradient)
    try:
        return gradient.kernel()
    finally:
        del gradient.grad_elec


@lru_cache(maxsize=1)
def _mp2_response_type():
    if __package__:
        from .mp2_derivatives import _Response
        return _Response
    import runpy
    from pathlib import Path
    return runpy.run_path(str(Path(__file__).with_name("mp2_derivatives.py")))["_Response"]


@lru_cache(maxsize=1)
def _gradient_integral_type():
    if __package__:
        from .mp2_derivatives import _GradientIntegrals
        return _GradientIntegrals
    import runpy
    from pathlib import Path
    return runpy.run_path(str(Path(__file__).with_name("mp2_derivatives.py")))["_GradientIntegrals"]


def _stencil_jk(mol, dm, pivot, slices, context):
    """Small HF Hessians only. Recontract at every geometry with its own density."""
    import numpy as np
    center, moving, state = context
    n = mol.nao
    # Patching wide shells or a short stencil costs more than direct J/K.
    # The full unpacked work array below is at most 1.5 MiB at 16 AOs.
    if (not 5 <= mol.natm <= 8 or not 13 <= n <= 16
            or slices[moving, 3]-slices[moving, 2] != 1
            or np.count_nonzero(slices[:, 3]-slices[:, 2] == 1) < 3
            or 8*3*n**4 > mol.max_memory*1e6*.05):
        return None
    if not state:
        cache = _gradient_integral_type()(center, state)
        state["cache"] = cache
        if not cache.enabled:
            return None
        p = np.arange(n)
        h = np.maximum.outer(p,p)
        state["kl"] = h*(h+1)//2 + np.minimum.outer(p,p)
        state["blocks"] = []
        read = cache.reader(center)
        for site, (a, b, lo, hi) in enumerate(slices):
            if site != pivot:
                args = dict(comp=3, aosym="s2kl", shls_slice=(int(a),int(b))+(0,mol.nbas)*3)
                read("int2e_ip1", **args)
                state["blocks"].append((lo, hi, args))
    cache = state["cache"]
    if not cache.enabled:
        return None
    # reader verifies basis, operator and changed centre. It refreshes every
    # block touching the displaced atom on i, j, k or l. Only k,l commute.
    read = cache.reader(mol)
    eri = np.zeros((3,n,n,n,n))
    for lo, hi, args in state["blocks"]:
        eri[:,lo:hi] = read("int2e_ip1", **args)[...,state["kl"]]
    return (-np.einsum("xijkl,...lk->...xij",eri,dm),
            -np.einsum("xijkl,...jk->...xil",eri,dm))


def _small_ip_enabled(mol):
    """Limit the packed bra derivative to small all-electron Windows jobs."""
    import sys
    if (sys.platform != "win32" or os.environ.get("AETHER_SMALL_IP","").lower() in ("off","false","0")
            or mol.nao > 40 or mol.cart or mol.omega or mol._pseudo or mol.has_ecp()):
        return False
    # At most one packed tensor plus row-wise exchange work arrays.
    n = mol.nao
    return 12*n**3*(n+1) + 144*n**3 <= mol.max_memory*1e6*.08


def _ip_density(dm):
    """Both orders of distinct kl are needed even for a non-symmetric density."""
    import numpy as np
    k,l = np.tril_indices(dm.shape[0])
    packed = dm[k,l]
    off = k != l
    packed[off] += dm[l[off],k[off]]
    return packed,k,l


def _small_s_bra(mol,a,b):
    """Spatial derivatives of s shells as ordinary p shells at the same centres."""
    from copy import copy
    import numpy as np
    from pyscf import gto, __version__
    # run() labels atoms separately, while NEO uses a single basis name.
    bases = mol.basis.values() if isinstance(mol.basis,dict) else (mol.basis,)
    if (__version__!='2.15.1' or type(mol) is not gto.Mole
            or 'intor' in vars(mol) or mol.cart or mol.omega or mol.has_ecp()
            or mol._pseudo or mol.spin or mol.charge or not mol.basis
            or not all(isinstance(x,str) and x.lower()=='6-31g' for x in bases)
            or np.any(mol._bas[a:b,gto.ANG_OF]) or np.any(mol._bas[:,gto.KAPPA_OF])
            or np.any(mol._bas[a:b,gto.NCTR_OF]!=1)
            or os.getenv('AETHER_S_BRA','').lower() in ('off','false','0')):
        return None
    # In libcint's normalization the real p_x polynomial carries sqrt(3)
    # relative to Y00. Differentiate the original contracted coefficients
    # primitive by primitive without renormalizing the derivative.
    db=mol._bas[a:b].copy()
    db[:,gto.ANG_OF]=1
    env=[mol._env]
    end=mol._env.size
    scale=-2/np.sqrt(3)
    for row in db:
        n=row[gto.NPRIM_OF]
        p=row[gto.PTR_EXP]
        c=row[gto.PTR_COEFF]
        env.append((scale*mol._env[p:p+n])*mol._env[c:c+n])
        row[gto.PTR_COEFF]=end
        end+=n
    augmented=copy(mol)
    augmented._bas=np.vstack((mol._bas,db))
    augmented._env=np.concatenate(env)
    # Only i is replaced. j, k and l still run over the original basis.
    raw=augmented.intor('int2e_sph',aosym='s2kl',
                        shls_slice=(mol.nbas,augmented.nbas)+(0,mol.nbas)*3)
    return raw.reshape(b-a,3,*raw.shape[1:]).transpose(1,0,2,3)


def _small_ip_jk(mol, dm, omit=None, *, only=None, blocks=None):
    """Negative bra derivatives. For UHF return J[alpha+beta] and both K matrices."""
    import numpy as np
    n = mol.nao
    j = np.zeros((3,n,n))
    spin = dm.ndim == 3
    k = np.zeros((len(dm) if spin else 1,3,n,n))
    packed,p,q = _ip_density(dm[0]+dm[1] if spin else dm)
    densities = dm if spin else (dm,)
    bounds = mol.ao_loc_nr()
    if only is not None:
        require(omit is None and 0 <= only[0] < only[1] <= mol.nbas,
                "Invalid derivative shell range")
        spans = (only,)
    else:
        spans = ((0,mol.nbas),) if omit is None else ((0,omit[0]),(omit[1],mol.nbas))
    for a,b in spans:
        if b<=a:
            continue
        rows = slice(bounds[a],bounds[b])
        # Only the final pair commutes. The omitted centre stays in j,k,l.
        ip = None if blocks is None else blocks.get((a,b))
        if ip is None:
            if omit is not None and not spin and b-a >= 4 and _small_ip_enabled(mol):
                ip = _small_s_bra(mol,a,b)
            if ip is None:
                ip = mol.intor('int2e_ip1_sph', comp=3, aosym='s2kl',
                               shls_slice=(a,b)+(0,mol.nbas)*3)
            if blocks is not None:
                blocks[a,b] = ip
        j[:,rows] = -np.einsum('xijt,t->xij',ip,packed)
        # Expand only after the contraction over j. The two contributions
        # to the diagonal are identical and must enter the sum once.
        terms = np.empty((3,bounds[b]-bounds[a],n,n))
        for index,density in enumerate(densities):
            terms[:,:,p,q] = np.einsum('xijt,jt->xit',ip,density[:,p])
            terms[:,:,q,p] = np.einsum('xijt,jt->xit',ip,density[:,q])
            k[index,:,rows] = -terms.sum(axis=2)
        del terms,ip
    return j,k if spin else k[0]


def _translation_gradient(gradient, audit, context=None, *, neo_point=False, stationary=None):
    """Vacuum HF: evaluate N-1 force rows and recover the last by translation."""
    from copy import copy
    import numpy as np
    from pyscf import __version__, scf
    from pyscf.grad import rhf, uhf
    from pyscf.scf import _vhf

    mf, mol = gradient.base, gradient.mol
    if (os.environ.get("AETHER_HF_GRADIENT") == "full"
            or __version__ != "2.15.1" or type(mf) not in (scf.hf.RHF, scf.uhf.UHF)
            or type(gradient) not in (rhf.Gradients, uhf.Gradients)
            or mf.mol is not mol or not mf.converged or mol.symmetry or mol.cart
            or mol._pseudo or mol.has_ecp() or mol.omega or mol.natm < 2
            or mol.natm > 8 or mol.nao > 80 or gradient.atmlst is not None
            or mf.do_disp() or mf.do_gcp() or mf.mo_coeff.dtype != np.float64
            or (not neo_point and any(k in vars(mf) for k in ("get_hcore", "get_veff")))
            or (neo_point and (type(mf) is not scf.hf.RHF or type(gradient) is not rhf.Gradients
                               or context is not None))
            or any(k in vars(mf) for k in ("get_jk", "nuc_grad_method"))
            or any(k in vars(gradient) for k in ("get_jk", "grad_elec", "extra_force", "kernel"))
            or not hasattr(rhf, "_calc_q_cond") or not hasattr(_vhf, "_VHFOpt")
            or not hasattr(_vhf.libcvhf, "CVHFnr_direct_ex_drv")):
        return None
    if neo_point and mol.nao > 25:
        # Larger dense NEO references need a verified saving from dropping
        # the widest centre, including the cost of the final full gradient.
        charges = sorted(mol.atom_charges())
        water_pair = mol.nao == 26 and mol.basis == "6-31g" and charges == [1,1,1,1,8,8]
        ammonia = (mol.nao == 29 and mol.basis in ("6-31g**", "cc-pvdz")
                   and charges == [1,1,1,7])
        wide = (_small_ip_enabled(mol) and mol.basis in ("6-31g**", "cc-pvdz")
                and ((mol.nao == 38 and charges in ([1,1,6,8], [1,1,8,8]))
                     or (mol.nao == 34 and charges == [1,1,1,1,6])))
        # For larger small-basis NEO-HF trials, the pivot saves an entire
        # derivative bra range. Require the same packed memory guard as the
        # final anchor check. The width test below rejects narrow pivots.
        packed = (mol.basis in ("6-31g","6-31g**","cc-pvdz")
                  and 4 <= mol.natm <= 6 and max(charges) <= 9
                  and _small_ip_enabled(mol) and os.getenv("AETHER_NEO_WIDE_IP") != "off")
        if mol.charge or not (water_pair or ammonia or wide or packed):
            return None
    slices = mol.aoslice_by_atom()
    widths = slices[:, 3] - slices[:, 2]
    pivot = int(np.argmax(widths))
    if widths[pivot] * 4 < mol.nao or min(widths) < 1 or min(mol.atom_charges()) < 1:
        return None
    # In (nabla_i j|kl), only the first index belongs to the differentiated
    # centre. Keep j,k,l unrestricted, including all shells on the pivot.
    excluded = tuple(map(int, slices[pivot, :2])) + (0, mol.nbas) * 3

    small_spin = (type(mf) is scf.uhf.UHF and context is None and not neo_point
                  and audit is not None and audit.get("denseUHFCalls") and 3 <= mol.natm <= 8 and mol.nao <= 24
                  and mf._eri is not None and mf._eri.ndim == 4
                  and "get_veff" not in vars(gradient))

    def partial_jk(m, dm):
        if neo_point and _small_ip_enabled(m):
            return _small_ip_jk(m, dm, excluded[:2])
        if context is not None:
            result = _stencil_jk(m, dm, pivot, slices, context)
            if result is not None:
                return result
        # For small NEO geometries building derivative screening bounds
        # costs more than contracting every remaining quartet directly.
        opt = None
        # In the small closed-shell optimization path, evaluate all
        # remaining quartets directly instead of computing screening bounds.
        tiny = (audit is not None and audit.get("denseRHFCalls")
                and type(mf) is scf.hf.RHF and mol.nao <= 16 and mf._eri is not None
                and mf._eri.ndim == 4 and context is None)
        if not (neo_point or tiny):
            opt = _vhf._VHFOpt(m, "int2e_ip1", "CVHFgrad_jk_prescreen", dmcondname="CVHFnr_dm_cond1")
            opt.q_cond = rhf._calc_q_cond(m, opt)
        j, k = _vhf.direct_mapdm(m._add_suffix("int2e_ip1"), "s2kl",
            ("lk->s1ij", "jk->s1il"), dm, 3, m._atm, m._bas, m._env,
            vhfopt=opt, shls_excludes=excluded)
        return -j, -k

    partial = copy(gradient)
    # A copied driver confines this override to the active force rows.
    # Preserve the displacements cache and any externally supplied fields.
    # Broader hydride UHF jobs carry their own eligibility flag. Do not
    # affect stencil gradients, explicit starts, or the RHF dimer path.
    larger_spin = (type(mf) is scf.uhf.UHF and audit is not None
                   and audit.get("uhfBranch", {}).get("hydrideChart", False))
    if (not neo_point and context is None and (mol.natm <= 5 or larger_spin)
            and "get_veff" not in vars(gradient)
            and _small_ip_enabled(mol)):
        def compact_veff(m, dm):
            blocks = None
            if stationary is not None and m is mol and _uhf_one_body(mf)[0] is not None:
                # Scoped to a single evaluate() at a fixed geometry. Every
                # orbital correction must still recontract the new density.
                blocks = stationary
            if blocks is None:
                j, k = _small_ip_jk(m, dm, excluded[:2])
            else:
                j, k = _small_ip_jk(m, dm, excluded[:2], blocks=blocks)
            return j-k if dm.ndim == 3 else j-.5*k
        partial.get_veff = compact_veff
    elif small_spin and hasattr(_vhf, "direct_bindm"):
        # For UHF only the sum of the two spin Coulomb matrices is
        # required. Compute J[D_alpha + D_beta] once and keep K separate.
        # Retain every quartet on the active centres. No q or DM screening.
        def spin_veff(m, dm):
            j, ka, kb = _vhf.direct_bindm(m._add_suffix("int2e_ip1"), "s2kl",
                ("lk->s1ij", "jk->s1il", "jk->s1il"),
                [dm[0]+dm[1], dm[0], dm[1]], 3, m._atm, m._bas, m._env,
                shls_excludes=excluded)
            # Centre derivatives have the opposite sign to int2e_ip1.
            return np.stack((ka, kb)) - j
        partial.get_veff = spin_veff
    else:
        partial.get_jk = partial_jk
    partial.verbose = min(gradient.verbose, 2)  # Do not log a partial force table.
    active = [i for i in range(mol.natm) if i != pivot]
    # NEO passes the inner RHF reference. Its modified field supplies the
    # orbital energies in the Pulay term. grad_elec still differentiates
    # the bare point-charge Hamiltonian. The caller adds nuclear terms.
    rows = partial.grad_elec(atmlst=active) if neo_point else partial.kernel(atmlst=active)
    full = np.empty((mol.natm, 3))
    full[active] = rows
    full[pivot] = -rows.sum(axis=0)
    if audit is not None:
        info = audit.setdefault("translationGradient", dict(anchor=pivot, calls=0))
        info["calls"] += 1
    if not neo_point:
        gradient.de = full
    return full


def _mp2_pair_gradient(gradient, response):
    """Reuse exact in-core HF integrals and omit one derivative centre."""
    from copy import copy
    import numpy as np
    from pyscf import __version__, ao2mo, gto, lib, mp, scf
    from pyscf.grad import mp2 as mp2_grad, ump2 as ump2_grad

    unrestricted = type(gradient) is ump2_grad.Gradients
    if (__version__ != "2.15.1" or sys.platform != "win32" or lib.num_threads() != 1
            or (not unrestricted and type(gradient) is not mp2_grad.Gradients)
            or os.getenv("AETHER_MP2_GRADIENT") == "full"
            or gradient.atmlst is not None
            or any(k in vars(gradient) for k in ("grad_elec","grad_nuc","kernel","_finalize"))):
        return None
    post,mol = gradient.base,gradient.mol
    solver, ref = (mp.ump2.UMP2, scf.uhf.UHF) if unrestricted else (mp.mp2.RMP2, scf.hf.RHF)
    if (type(post) is not solver or type(mol) is not gto.Mole or post.mol is not mol
            or type(post._scf) is not ref or post.t2 is None
            or mol.spin not in ((1,2) if unrestricted else (0,))
            or mol.cart or mol.symmetry or mol.has_ecp() or mol._pseudo or mol.omega
            or not 2 <= mol.natm <= 8 or not (9 if unrestricted else 5) <= mol.nao <= 24
            or "intor" in vars(mol)
            or not np.isin(mol.atom_charges(),(1,3,6,7,8,9)).all() or mol.charge):
        return None
    mf = post._scf
    if (mf.mol is not mol or not mf.converged or mf.do_disp() or mf.do_gcp()
            or not isinstance(mf.mo_coeff,np.ndarray) or mf.mo_coeff.dtype != np.float64
            or not isinstance(mf.mo_occ,np.ndarray) or mf.mo_occ.ndim != 1 + int(unrestricted)
            or not np.all(np.isin(mf.mo_occ,(0.,1.) if unrestricted else (0.,2.)))
            or (unrestricted and tuple(mf.mo_occ.sum(axis=1)) != mol.nelec)
            or any(getattr_static(mf,k,None) is not None for k in
                   ("with_df","with_solvent","with_x2c","mm_mol","disp"))
            or any(k in vars(mf) for k in ("get_hcore","get_veff","get_ovlp","get_jk","nuc_grad_method"))):
        return None
    n = mol.nao
    pairs = n*(n+1)//2
    eri = mf._eri
    budget = float(post.max_memory)
    if (not isinstance(eri,np.ndarray) or eri.dtype != np.float64
            or eri.shape != (pairs*(pairs+1)//2,) or not eri.flags.c_contiguous
            or 8*(pairs*pairs+n*n*pairs*3) > 1e6*min(24.,.05*budget,budget-lib.current_memory()[0])):
        return None

    # Imat and the MP2 orbital response require every centre, including
    # the anchor. Only the derivative on its first AO index is redundant.
    # The driver contracts that slab exclusively into its own force row.
    spans = mol.aoslice_by_atom()
    anchor = int(np.argmax(spans[:,3]-spans[:,2]))
    s0,s1 = map(int,spans[anchor,:2])
    loc = mol.ao_loc_nr()
    data = ao2mo.restore(4,eri,n)
    ids = np.arange(n)
    lo,hi = np.minimum.outer(ids,ids),np.maximum.outer(ids,ids)
    index = hi*(hi+1)//2+lo
    seen = []
    slabs = []
    def reader(name, *args, **kwargs):
        span = kwargs.get("shls_slice")
        if (not args and isinstance(span,tuple) and span[2:]==(0,mol.nbas)*3
                and kwargs.get("aosym")=="s2kl"):
            a,b = span[:2]
            if name=="int2e" and len(kwargs)==2:
                slabs.append((a,b))
                return data[index[loc[a]:loc[b]]]
            if (name=="int2e_ip1" and kwargs.get("comp")==3 and len(kwargs)==3
                    and s0<=a<b<=s1):
                seen.append((a,b))
                return np.zeros((3,loc[b]-loc[a],n,pairs))
        return mol.intor(name,*args,**kwargs)

    # Scope both the integral reader and the temporary gradient to this call.
    local = copy(gradient)
    local.mol = mol.copy(deep=False)
    local.mol.intor = reader
    # Publish only complete, reconstructed gradients in verbose CLI jobs.
    local._finalize = lambda: None
    value = _run_gradient(local,response)
    if seen:
        require(seen[0][0]==s0 and seen[-1][1]==s1 and
                all(u[1]==v[0] for u,v in zip(seen,seen[1:])),
                "Incomplete MP2 derivative centre")
        value[anchor] = -value[np.arange(mol.natm)!=anchor].sum(axis=0)
    gradient.de = value
    gradient._finalize()
    return value,anchor if seen else None,len(slabs)



def _checked_gradient(gradient, audit, *, context=None, stationary=None):
    if type(gradient).__module__ in ("pyscf.grad.rhf", "pyscf.grad.uhf"):
        value = _translation_gradient(gradient, audit, context, stationary=stationary)
        if value is not None:
            return value
    if type(gradient).__module__ not in ("pyscf.grad.mp2", "pyscf.grad.ump2"):
        return _run_gradient(gradient)
    # A frozen/active degeneracy creates a separate singular denominator
    # before CPHF. A small response residual cannot certify that partition.
    import numpy as np
    post = gradient.base
    if isinstance(post.frozen, (int, np.integer)) and post.frozen:
        frozen = int(post.frozen)
        for e, occ in zip(np.atleast_2d(post._scf.mo_energy), np.atleast_2d(post.mo_occ)):
            occupied = e[occ > 0]
            require(frozen < occupied.size < e.size, "MP2 requires active occupied and virtual orbitals.")
            separation = np.min(occupied[frozen:]) - np.max(occupied[:frozen])
            require(separation > 64*np.finfo(float).eps*max(1., np.max(abs(occupied))),
                    "Frozen MP2 partition splits degenerate orbitals. Use a complete shell.")
    response = _mp2_response_type()()
    pair = _mp2_pair_gradient(gradient, response)
    if pair is None:
        value = _run_gradient(gradient, response)
    else:
        value,anchor,slabs = pair
        if audit is not None:
            stats = audit.setdefault("mp2IntegralReuse",dict(calls=0,slabs=0,anchor=anchor))
            stats["calls"] += 1
            stats["slabs"] += slabs
    if response.residual is None:
        raise RuntimeError("Missing MP2 orbital response verification.")
    if audit is not None:
        record = audit.setdefault("mp2Response", dict(calls=0, direct=0, products=0, maxResidual=0.))
        record["calls"] += 1
        record["direct"] += int(response.path == "ao-pair")
        record["products"] += response.products
        record["maxResidual"] = max(record["maxResidual"], response.residual)
    return value


def _record_stage(execution, row):
    """Bound detailed history without dropping early work from long scans."""
    recent = execution["stages"]
    if len(recent) == 24:
        first = recent.pop(0)
        prior = execution.setdefault("priorStages", dict(count=0, cycles=0, seconds=0.))
        prior["count"] += 1
        prior["cycles"] += first["cycles"]
        prior["seconds"] += first["seconds"]
    recent.append(row)


def _uks_hydride(mol, task, opts):
    """Narrow UKS subset of the ordinary small-grid BFGS preconditioner."""
    spectrum = (task == "optfreq" and opts.get("numericalHessian") is False
                and os.getenv("AETHER_OPT_SPECTRUM") != "off")
    return ((task == "opt" or spectrum) and mol.natm == 3 and not mol.charge
            and (tuple(sorted(mol.atom_charges())), mol.spin) in (((1,1,6),2), ((1,1,7),1))
            and opts["grid"] == 2 and opts["stability"] == "none"
            and opts["optGradientTol"] == 1.e-5 and opts["convTol"] <= 1.e-11
            and opts["maxCycle"] >= 40 and opts["diisSpace"] == 8
            and os.getenv("AETHER_UKS_METRIC") != "off")


def _uks_metric_scale(mf, step):
    """Bound loss of occupied space to basis motion before the first trial.

    A singular value of L_new^-1 S_new,old C_occ bounds the possible
    overlap with the new occupied space from above, regardless of SCF.
    Only scale the positive initial metric. The line search still uses
    true energies and all moving-grid Cartesian derivatives.
    """
    import numpy as np
    from pyscf import gto
    mol = mf.mol
    coords = mol.atom_coords()
    occupied = [c[:,n>0] for c,n in zip(mf.mo_coeff, mf.mo_occ)]
    for scale in (1., .75, .5, .25):
        trial = mol.set_geom_(coords - scale*step.reshape(-1,3), unit="Bohr", inplace=False)
        cross = gto.intor_cross("int1e_ovlp", trial, mol)
        try:
            chol = np.linalg.cholesky(trial.intor_symmetric("int1e_ovlp"))
            transport = np.linalg.solve(chol, cross)
            score = min(np.linalg.svd(transport@c, compute_uv=False)[-1] for c in occupied)
        except np.linalg.LinAlgError:
            return None
        if score >= .93:
            return scale
    return None


def _hydride_reference(mf):
    """Screen initial doublet/triplet hydrides before changing the BFGS path."""
    import numpy as np
    z = mf.mol.atom_charges()
    if not 3 <= len(z) <= 4 or list(z[z != 1]) not in ([6], [7], [8]):
        return False
    spin = mf.mol.spin
    if spin not in (1, 2) or not mf.converged:
        return False
    for occ, levels in zip(mf.mo_occ, mf.mo_energy):
        if not (np.any(occ == 1) and np.any(occ == 0)):
            return False
        if not np.min(levels[occ == 0]) - np.max(levels[occ == 1]) >= 1.e-5:
            return False
    return abs(float(mf.spin_square()[0]) - spin*(spin+2)/4) <= .1


def _fragment_contact(xyz, hydrogen, donor, acceptor):
    """Return None outside the chart, otherwise a contact flag (bohr)."""
    import numpy as np
    dh = xyz[hydrogen]-xyz[donor]
    ha = xyz[acceptor]-xyz[hydrogen]
    d, r = np.linalg.norm(dh), np.linalg.norm(ha)
    if not 1.5 <= d <= 2.1 or r < 2.65:
        return None
    return bool(r <= 4.35 and dh @ ha >= .90*d*r)


def _oh_water_contact(mol, *, water_donor):
    """Require one directional hydrogen bond before starting doublet SCF."""
    import numpy as np
    z, xyz = mol.atom_charges(), mol.atom_coords()
    if sorted(z.tolist()) != [1,1,1,8,8]:
        return False
    left, right = np.flatnonzero(z == 8)
    if not 4.5 <= np.linalg.norm(xyz[left]-xyz[right]) <= 6.2:
        return False
    groups = {left:[left], right:[right]}
    contacts = []
    for i in np.flatnonzero(z == 1):
        a, b = left, right
        if np.linalg.norm(xyz[i]-xyz[b]) < np.linalg.norm(xyz[i]-xyz[a]):
            a, b = b, a
        present = _fragment_contact(xyz, i, a, b)
        if present is None:
            return False
        groups[a].append(i)
        if present:
            contacts.append(a)
    if len(contacts) != 1 or len(groups[contacts[0]]) != (3 if water_donor else 2):
        return False
    groups = sorted(groups.values(), key=len)
    o, h, k = groups[1]
    # Exclude bridged, collapsed and nearly linear water geometries.
    u, v = xyz[h]-xyz[o], xyz[k]-xyz[o]
    cosine = (u @ v)/(np.linalg.norm(u)*np.linalg.norm(v))
    return -.65 < cosine < .05 and _fragment_chart(xyz,groups) is not None


def _dimer_metric(z, xyz, labels, h, gradient, ref, *, rotor=False):
    """Separate rigid fragment motion from internal stretching in a single H bond."""
    import numpy as np
    if ref is None or not ref.converged or ref.mol.spin not in (0,1) or ref.mol.charge:
        return None
    heavy = np.flatnonzero(z != 1)
    if len(heavy) != 2 or not all(z[i] in (7,8,9) for i in heavy):
        return None
    # A single unconstrained starting orientation can miss a soft
    # torsion. Only open the water-ammonia branch for paired trials.
    if 7 in z and (sorted(z[heavy]) != ([7,8] if rotor else [7,9]) or ref.mol.spin
                   or os.getenv("AETHER_RHF_DIMER_OPT") == "cartesian"
                   or os.getenv("AETHER_POLYHYDRIDE") == "off" or not _hessian_branch(ref)):
        return None
    occ = np.asarray(ref.mo_occ)
    levels = np.asarray(ref.mo_energy)
    if ref.mol.spin:
        # OH and water have five and six rigid fragment modes respectively.
        if (sorted(z.tolist()) != [1,1,1,8,8] or not _hessian_branch(ref)
                or sorted(np.count_nonzero(labels == labels[k]) for k in heavy) != [2,3]):
            return None
    elif (occ.ndim != 1 or not np.all((occ == 0) | (occ == 2))
            or not np.any(occ == 2) or not np.any(occ == 0)
            or not levels[occ == 0].min() - levels[occ == 2].max() >= 1.e-5):
        return None
    i, j = heavy
    if labels[i] == labels[j] or not 4.5 <= np.linalg.norm(xyz[i]-xyz[j]) <= 6.2:
        return None
    contacts = 0
    projector = np.zeros_like(h)
    for donor, acceptor in ((i,j),(j,i)):
        idx = np.flatnonzero(labels == labels[donor])
        if not ref.mol.spin and len(idx) != 11-z[donor]:
            return None
        for atom in idx[z[idx] == 1]:
            present = _fragment_contact(xyz, atom, donor, acceptor)
            if present is None:
                return None
            contacts += present
        # Orthogonal projector onto translations and rotations about the
        # centroid. HF contributes only two independent rotations.
        delta = xyz[idx]-np.mean(xyz[idx],axis=0)
        rot = np.cross(np.eye(3)[None,:,:],delta[:,None,:]).transpose(0,2,1)
        modes = np.column_stack((np.tile(np.eye(3),(len(idx),1)),rot.reshape(-1,3)))
        u, s, _ = np.linalg.svd(modes,full_matrices=False)
        axes = u[:,s>1.e-7]
        if axes.shape[1] != (5 if len(idx)==2 else 6):
            return None
        ids = (3*idx[:,None]+np.arange(3)).ravel()
        projector[np.ix_(ids,ids)] = axes @ axes.T
    if contacts != 1:
        return None
    # Lower the 0.20 floor to 0.04 for soft modes. Back off the
    # preconditioner if any proposed atomic displacement exceeds 0.35 bohr.
    for reduction in (.16,.12,0.):
        inv = np.linalg.inv(h - reduction*projector)
        inv = (inv+inv.T)*.5
        if np.linalg.norm((inv @ gradient).reshape(-1,3),axis=1).max() <= .35:
            return inv
    # A large predicted initial shift can originate from a stiff internal
    # coordinate. Only the search direction needs to be capped. The fragment
    # chart also checks the actual displacement and the accepted energy.
    if (not ref.mol.spin and len(z) == 6 and os.getenv("AETHER_RHF_DIMER_OPT") != "cartesian"
            and os.getenv("AETHER_FRAGMENT_TRUST") != "off"
            and _hessian_branch(ref)):
        step = inv @ gradient
        size = np.linalg.norm(step.reshape(-1,3),axis=1).max()
        if .35 < size <= .70 and gradient @ step > 0.:
            # This rank-one change keeps the inverse positive definite.
            limited = inv - ((1.-.35/size)/(gradient @ step))*np.outer(step,step)
            return (limited+limited.T)*.5
    return None


def _bond_metric(mol, gradient, *, dimer_ref=None, info=None, rotor=False):
    """Initial inverse curvature for connected light molecules or screened pairs."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    if not 3 <= mol.natm <= 64 or os.getenv("AETHER_OPT_METRIC") == "identity":
        return None
    z = mol.atom_charges()
    if min(z) < 1 or max(z) > 10:
        return None
    xyz = mol.atom_coords()
    radii = COVALENT[z]
    # Isotropic floor for bends and torsions, plus rank-one stretches.
    # These are optimizer scales in Ha/bohrﾂｲ, never energy or force terms.
    h = np.eye(3*len(z))*0.20
    labels = np.arange(len(z))
    for i in range(len(z)):
        for j in range(i):
            v = xyz[i] - xyz[j]
            d = np.linalg.norm(v)
            r = d / (radii[i]+radii[j])
            if r < 0.72:
                return None
            if r > 1.25:
                continue
            labels[labels == labels[j]] = labels[i]
            a, b = slice(3*i,3*i+3), slice(3*j,3*j+3)
            block = 0.40 * np.outer(v,v) / (d*d)
            h[a,a] += block
            h[b,b] += block
            h[a,b] -= block
            h[b,a] -= block
    if len(set(labels)) > 1:
        if len(set(labels)) != 2:
            return None
        inv = _dimer_metric(z, xyz, labels, h, gradient, dimer_ref, rotor=rotor)
        if inv is not None and info is not None:
            info["metric"] = "dimer"
            info["groups"] = sorted(([i, *np.flatnonzero((labels==labels[i]) & (z==1))]
                                     for i in np.flatnonzero(z!=1)), key=len)
        return inv
    inv = np.linalg.inv(h)
    inv = (inv+inv.T)*0.5
    if np.linalg.norm((inv @ gradient).reshape(-1,3),axis=1).max() > 0.35:
        return None
    return inv


def _rotor_seeds(x, groups):
    """Two mirror-symmetric trial orientations for a water donor and an
    approximately axial pyramidal acceptor. No constraints during relaxation.
    """
    import numpy as np
    from scipy.spatial.transform import Rotation
    (a,*ha),(b,*hb) = groups
    if len(ha)!=2 or len(hb)!=3:
        return ()
    contacts = [_fragment_contact(x,h,a,b) for h in ha]
    if None in contacts or sum(contacts)!=1:
        return ()
    axis = x[b]-x[a]
    if np.linalg.norm(axis)<4.5:
        return ()
    axis /= np.linalg.norm(axis)
    normal = np.cross(axis,np.mean(x[ha],axis=0)-x[a])
    if np.linalg.norm(normal)<.45:
        return ()
    normal /= np.linalg.norm(normal)
    project = np.eye(3)-np.outer(normal,normal)
    reflect = 2*project-np.eye(3)
    r = x[hb]-x[b]
    if min(np.linalg.norm(r,axis=1))<1.5:
        return ()
    n = project@r.mean(axis=0)
    if n@axis < .35 or np.linalg.norm(np.cross(n,axis)) > .35:
        return ()
    n /= np.linalg.norm(n)
    radial = np.cross(n,normal)
    seeds = []
    for sign in (1,-1):
        t = radial*sign
        row = int(np.argmax((r@t)/np.linalg.norm(r,axis=1)))
        phi = np.arctan2((r@np.cross(t,n))[row],(r@t)[row])
        y = x.copy()
        y[ha] = x[a]+(x[ha]-x[a])@project
        y[hb] = x[b]+Rotation.from_rotvec(n*phi).apply(r)
        j,k = [i for i in hb if i!=hb[row]]
        y[hb[row]] = x[b]+(y[hb[row]]-x[b])@project
        y[j] = x[b]+.5*((y[j]-x[b])+reflect@(y[k]-x[b]))
        y[k] = x[b]+reflect@(y[j]-x[b])
        if (np.linalg.det(y[hb]-x[b])*np.linalg.det(r)<=0.
                or max(abs(np.linalg.norm(y[hb]-x[b],axis=1)-np.linalg.norm(r,axis=1)))>.25
                or _fragment_chart(y,groups) is None):
            return ()
        seeds.append(y.ravel())
    return seeds


def _rotor_restart(endpoint, groups, proposal, inverse):
    """Turn the relaxed pyramid over its axis and transport the BFGS metric.

    Use a proper cyclic relabelling of equivalent sites to match the requested
    orientation. This is an initial guess only. No wavefunction, energy, force
    or Hessian for vibrational analysis is borrowed from the first minimum.
    """
    import numpy as np
    if inverse is None or not np.isfinite(inverse).all():
        return proposal, None
    center, *sites = groups[1]
    xyz = endpoint.reshape(-1,3).copy()
    ref = proposal.reshape(-1,3)
    r = xyz[sites]-xyz[center]
    axis = r.mean(axis=0)
    length = np.linalg.norm(axis)
    if length < .35:
        return proposal, None
    axis /= length
    turn = 2*np.outer(axis,axis)-np.eye(3)
    turned = r@turn
    offsets = ref[sites]-ref[center]
    order = min(([0,1,2],[1,2,0],[2,0,1]),
                key=lambda perm: np.linalg.norm(turned[perm]-offsets))
    xyz[sites] = xyz[center]+turned[order]
    if (np.linalg.norm(xyz-ref,axis=1).max() > .75
            or not _rotor_seeds(xyz,groups) or _fragment_chart(xyz,groups) is None):
        return proposal, None
    # Freeze the rotation at the seed. Act on displacements relative to
    # the heavy site so that rigid translations remain unchanged.
    transform = np.eye(xyz.size).reshape(-1,3,xyz.size)
    transform[sites] = transform[center]+turn@(
        transform[np.array(sites)[order]]-transform[center])
    transform = transform.reshape(xyz.size,xyz.size)
    return xyz.ravel(), transform@inverse@transform.T


def _relax_rotor(x0, groups, evaluate, last, steps, tol):
    """Compare two variationally relaxed starts within one step budget."""
    import numpy as np
    seeds = _rotor_seeds(x0.reshape(-1,3),groups)
    initial = last.copy()
    calls = used = 0
    results = []
    records = []
    metric = {}
    for seed in seeds:
        current = initial.copy()
        if results:
            seed, metric["initial"] = _rotor_restart(
                results[0][0]["x"],groups,seed,metric.get("inverse"))
        path = []
        def trial(x):
            nonlocal calls
            last.update(current)
            calls += int(not np.array_equal(last["x"],x))
            point = evaluate(x)
            if not _hessian_branch(last["mf"]):
                return None
            return point
        def record(x):
            current.update(last)
            path.append(dict(atoms=geometry(last["mf"].mol),energy=float(last["mf"].e_tot)))

        prior = calls
        if trial(seed) is None:
            break
        record(seed)
        start = calls
        chart = _fragment_chart(seed.reshape(-1,3),groups)
        # Shorter first translations and rotations limit backtracking
        # when both rigid fragments have orientational freedom.
        chart.scales[:12] = [8.]*6+[12.]*3+[32.]*3
        _relax_fragments(chart,seed,trial,record,steps//2-1,tol,groups=groups,
                         rotor_metric=metric)
        used += len(path)
        force = float(abs(current["grad"]).max())
        records.append(dict(seedHa=path[0]["energy"],energyHa=path[-1]["energy"],
                            forceHaBohr=force,steps=len(path)-1,trials=calls-start,scfEvaluations=calls-prior))
        if force > tol:
            break
        results.append((current,path))
    last.update(initial)
    if len(results)==2:
        best = min(range(2),key=lambda i:records[i]["energyHa"])
        gain = initial["mf"].e_tot-records[best]["energyHa"]
        gap = abs(records[0]["energyHa"]-records[1]["energyHa"])
        if min(gain,gap)>10*initial["mf"].conv_tol:
            state,path = results[best]
            # Drop the uphill part of a proposal before recording the
            # selected trajectory. Count every SCF including discarded trials.
            i = next(i for i,v in enumerate(path) if v["energy"]<initial["mf"].e_tot)
            last.update(state)
            return path[i:], calls, used, dict(candidates=records,selected=best,splitHa=gap,
                                                  stepsUsed=used,discardedPrefix=i)
    return [],calls,used,None




def _polyhydride_chart(xyz, groups):
    """Anchor a non-linear hydride at its heavy site and remove rigid rotation
    from its linear displacement space. All shape modes remain variational.
    """
    import numpy as np
    eye = np.eye(3)
    # Internal columns consist of radial displacements and their
    # orthogonal complement inside the nonrotating subspace.
    frames = []
    rotation, shape = 6, 6+sum(2 if len(g)==2 else 3 for g in groups)
    scales = [18.]*6+[110.]*(shape-6)
    for center,*atoms in groups:
        r = xyz[atoms]-xyz[center]
        lengths = np.linalg.norm(r,axis=1)
        unit = r/lengths[:,None]
        n = len(atoms)
        if n == 1:
            axes = np.linalg.svd(unit,full_matrices=True)[2][1:]
            modes = unit.T
        else:
            axes = eye
            rad = (np.eye(n)[:,None,:]*unit[:,:,None]).reshape(3*n,n)
            rot = np.cross(eye[None,:,:],r[:,None,:]).transpose(0,2,1).reshape(3*n,3)
            u, s, _ = np.linalg.svd(np.column_stack((rot,rad)),full_matrices=True)
            if s[-1] < .25:
                return None
            modes = np.column_stack((rad,u[:,3+n:]))
        rs = slice(rotation,rotation+len(axes))
        ds = slice(shape,shape+modes.shape[1])
        frames.append((center,atoms,r,axes,modes.reshape(n,3,-1),rs,ds))
        rotation, shape = rs.stop, ds.stop
        scales.extend([1.7]*n+[6.]*(modes.shape[1]-n))

    def chart(q):
        jac = np.zeros((len(xyz),3,xyz.size))
        out = np.empty_like(xyz)
        for i,(center,atoms,r,axes,modes,rs,ds) in enumerate(frames):
            t = slice(3*i,3*i+3)
            out[center] = xyz[center]+q[t]
            jac[center,:,t] = eye
            omega = q[rs]@axes
            if np.linalg.norm(omega)>4.:
                return None
            left = np.linalg.inv(eye-.5*np.cross(omega,eye).T)
            mat = 2*left-eye
            v = r+modes@q[ds]
            lengths = np.linalg.norm(v,axis=1)
            if lengths.min()<1. or lengths.max()>2.7:
                return None
            if len(atoms)==3 and (np.linalg.det(v)*np.linalg.det(r)<=0. or abs(np.linalg.det(v))<.5):
                return None
            out[atoms] = out[center]+v@mat.T
            jac[atoms,:,t] = eye
            jac[atoms,:,ds] = mat@modes
            jac[atoms,:,rs] = left@np.cross(axes[None,:,:],(v@left.T)[:,None,:]).transpose(0,2,1)
        (a,*ha),(b,*hb) = groups
        if (np.linalg.norm(out[a]-out[b]) < 4. or np.linalg.norm(out[ha]-out[b],axis=1).min() < 2.4
                or np.linalg.norm(out[hb]-out[a],axis=1).min() < 2.4):
            return None
        return (out if q.any() else xyz).ravel(),jac.reshape(xyz.size,xyz.size)
    chart.scales = scales
    chart.rotation_end = rotation
    return chart if chart(np.zeros(xyz.size)) is not None else None


def _fragment_chart(xyz, groups):
    """Two flexible hydrides. Lengths in bohr and angles in radians."""
    import numpy as np
    if any(len(group)==4 for group in groups):
        return _polyhydride_chart(xyz,groups)
    eye = np.eye(3)
    # First the two origins, then rotations (2 or 3), lengths and HOH angles.
    # Each fragment has as many rotation coordinates as atoms.
    n = len(xyz)
    orientation, length, bend = 6, 6+n, 4+2*n
    frames = []
    for center, *atoms in groups:
        bonds = xyz[atoms]-xyz[center]
        lengths = np.linalg.norm(bonds,axis=1)
        unit = bonds/lengths[:,None]
        if len(atoms)==1:
            # Drop the rotation about the bond of a linear fragment.
            axis = unit[0]
            perp = np.cross(axis, eye[np.argmin(abs(axis))])
            perp /= np.linalg.norm(perp)
            axes = np.array([perp,np.cross(axis,perp)])
            frame = (axis,None,None)
        else:
            u,v = unit
            angle = np.arccos(np.clip(u@v, -1., 1.))
            if not .6 < angle < 2.7:
                return None
            frame = ((u+v)/np.linalg.norm(u+v),(u-v)/np.linalg.norm(u-v),angle)
            axes = eye
        rotation = slice(orientation,orientation+len(axes))
        frames.append((center,atoms,lengths,axes,frame,rotation,length,bend))
        orientation += len(axes)
        length += len(atoms)
        bend += len(atoms)-1

    def chart(q):
        x = np.empty_like(xyz)
        jac = np.zeros((n,3,3*n))
        for i,(center,atoms,lengths,axes,frame,rotation,start,angle_idx) in enumerate(frames):
            origin = slice(3*i,3*i+3)
            x[center] = xyz[center]+q[origin]
            jac[center,:,origin] = eye
            rot = q[rotation]@axes
            if np.linalg.norm(rot)>4.:
                return None
            # Cayley map R = 2L - I, dR = L d[rot]_x L.
            left = np.linalg.inv(eye-.5*np.cross(rot,eye).T)
            mat = 2*left-eye
            axis, tangent, angle = frame
            if angle is not None:
                theta = angle+q[angle_idx]
                if not .6 < theta < 2.7:
                    return None
                c,s = np.cos(.5*theta),np.sin(.5*theta)
            for j,atom in enumerate(atoms):
                r = lengths[j]+q[start+j]
                if not 1. <= r <= 2.7:
                    return None
                direction = axis
                if angle is not None:
                    sign = 1.-2.*j
                    direction = c*axis+sign*s*tangent
                    jac[atom,:,angle_idx] = .5*r*mat@(sign*c*tangent-s*axis)
                jac[atom,:,origin] = eye
                jac[atom,:,start+j] = mat@direction
                jac[atom,:,rotation] = r*left@np.cross(axes,left@direction).T
                x[atom] = x[center]+r*jac[atom,:,start+j]
        # Leave this local coordinate chart before a possible H exchange.
        (a,*ha),(b,*hb) = groups
        if (np.linalg.norm(x[a]-x[b]) < 4. or np.linalg.norm(x[ha]-x[b],axis=1).min() < 2.4
                or np.linalg.norm(x[hb]-x[a],axis=1).min() < 2.4):
            return None
        return (x if q.any() else xyz).ravel(), jac.reshape(xyz.size,xyz.size)
    return chart


def _bent_chart(mol):
    """Three shape coordinates of an isolated bent H-X-Y radical.

    Fix the heavy bond direction and midpoint to remove rigid motions.
    Bend by moving the hydrogen side only. Distances in bohr,
    angle in radians. Reject a linear or ambiguous hydrogen assignment.
    """
    import numpy as np
    from pyscf.data.radii import COVALENT

    xyz = mol.atom_coords()
    z = mol.atom_charges()
    if (mol.natm != 3 or np.count_nonzero(z == 1) != 1
            or sorted(z) not in ([1,6,8],[1,7,8],[1,8,8])):
        return None
    h = int(np.argmin(z))
    ends = np.flatnonzero(z != 1)
    i,j = ends[np.argsort(np.linalg.norm(xyz[ends]-xyz[h],axis=1))]
    radii = COVALENT[z]
    scale = np.array([radii[h]+radii[i], radii[j]+radii[i]])
    arms = xyz[[h,j]]-xyz[i]
    initial = np.linalg.norm(arms,axis=1)
    if np.any(initial < .75*scale) or np.any(initial > 1.25*scale):
        return None
    a,b = arms/initial[:,None]
    theta = np.arccos(np.clip(a@b,-1.,1.))
    if not 1.4 < theta < 2.65:
        return None
    perpendicular = a-(a@b)*b
    perpendicular /= np.linalg.norm(perpendicular)
    centre = .5*(xyz[i]+xyz[j])
    if z[j] != 8:
        return None

    def chart(q):
        r = initial + q[:2]
        t = theta + q[2]
        if not 1.3 < t < 2.75 or np.any(r < .72*scale) or np.any(r > 1.30*scale):
            return None
        c,s = np.cos(t),np.sin(t)
        jac = np.zeros((3,3,3))
        jac[h,:,0] = c*b+s*perpendicular
        jac[h,:,1] = jac[i,:,1] = -.5*b
        jac[j,:,1] = .5*b
        jac[h,:,2] = r[0]*(-s*b+c*perpendicular)
        x = jac[:,:,:2]@r
        if np.linalg.norm(x[h]-x[j]) <= 1.25*(radii[h]+radii[j]):
            return None
        x += centre
        return (x if q.any() else xyz).ravel(), jac.reshape(9,3)
    return chart if chart(np.zeros(3)) is not None else None


def _relax_fragments(chart, x, evaluate, accept, max_steps, tol, *, groups=None, tight_scf=False, refine_uhf=False, bent=False, rotor_metric=None, core_charges=None):
    """BFGS with an Armijo search. Terminate only on Cartesian forces."""
    import numpy as np
    n = x.size//3
    q = np.zeros(3 if bent else x.size)
    start = chart(q)
    if start is None:
        return x
    _, jac = start
    # Initial optimizer scales, independent of the electronic Hamiltonian.
    h = np.diag([2.,1.25,4.] if bent else [18.]*6+[110.]*n+[1.7]*(n-2)+[5.]*(n-4))
    if hasattr(chart, "scales"):
        h = np.diag(chart.scales)
    # A small Cartesian residual can dominate a soft torsional mode.
    # Refine both orientations inside the original step/force limits.
    goal = tol
    if rotor_metric is not None:
        goal = min(tol,1.e-10)
        if rotor_metric.get("initial") is not None:
            t = np.linalg.inv(jac)
            hint = t@rotor_metric["initial"]@t.T
            hint = .5*(hint+hint.T)
            values = np.linalg.eigvalsh(hint)
            if values[0] > 1.e-10 and values[-1] < 1.e8:
                h = hint
    energy, grad = evaluate(x)
    g = jac.T@grad
    # A rotating open-shell fragment can move almost tangentially to a
    # shallow valley for many consecutive truncated steps. Allow a longer
    # trial only after two aligned, boundary-limited, downhill moves.
    grow = ((tight_scf and tol <= 3.e-7 or refine_uhf)
            and n == 5 and groups is None and os.name == "nt"
            and os.getenv("AETHER_FRAGMENT_RADIUS") != "fixed")
    radius = .25
    previous = None
    for step in range(max_steps):
        if abs(grad).max() <= goal:
            break
        p = -(h@g)
        scale = min(1., radius/max(np.linalg.norm((jac@p).reshape(-1,3),axis=1).max(), 1.e-30))
        if bent:
            # Limit translation of tight heavy-atom core orbitals.
            scale = min(scale, .10/max(abs(p[1]),1.e-30))
        p *= scale
        for trial in range(10):
            mapped = chart(q+p)
            if mapped is None:
                if radius > .25 and trial == 0:
                    p *= .25/radius
                    continue
                return x
            y, j = mapped
            if core_charges is not None:
                # Use actual displacements after the nonlinear mapping. A
                # single scale preserves the descent direction in q.
                size = np.max(core_charges*np.linalg.norm((y-x).reshape(-1,3),axis=1))
                if size > .5:
                    p *= .48/size
                    continue
            if np.linalg.norm((y-x).reshape(-1,3),axis=1).max() <= radius+.01:
                point = evaluate(y)
                if point is None:
                    return x
                e, dy = point
                if e <= energy+1.e-4*(g@p):
                    break
                # At a stationary point the predicted decrease can be below
                # rounding noise in the total energy. Require the actual force
                # limit and a reduced force after a downhill search direction.
                if (groups is not None and abs(dy).max() <= tol
                        and abs(e-energy) <= 8*np.spacing(abs(energy))
                        and g@p < 0 and abs(dy).max() < abs(grad).max()):
                    break
            p *= .5
        else:
            break
        if grow:
            # For a scaled inverse-BFGS step, p.T B p = -scale * g.T p.
            predicted = -(1.-.5*scale)*(g@p)
            if trial == 0 and scale < 1. and 0. < .65*predicted <= energy-e:
                displacement = y-x
                direction = displacement/np.linalg.norm(displacement)
                if previous is not None and previous@direction > .9:
                    radius = min(.5, 1.6*radius)
                else:
                    radius = .25
                previous = direction
            else:
                previous = None
                radius = .25
        accept(y)
        new_g = j.T@dy
        delta = new_g-g
        curvature = p@delta
        # A fixed floor discards the last useful secants near stationarity.
        floor = (max(1.e-22,1.e-8*np.linalg.norm(p)*np.linalg.norm(delta))
                 if rotor_metric is not None else 1.e-12)
        if curvature > floor:
            u = np.eye(q.size)-np.outer(p,delta)/curvature
            h = u@h@u.T+np.outer(p,p)/curvature
        q += p
        x, jac, energy, grad, g = y, j, e, dy, new_g
        if groups is not None and np.linalg.norm(q[6:getattr(chart,"rotation_end",6+n)]) > 1.5:
            # A donor reversal can rotate a fragment almost 180 degrees.
            # Recenter the Cayley map and transport the inverse curvature
            # so that the next Cartesian displacement stays unchanged.
            chart = _fragment_chart(x.reshape(-1,3),groups)
            q = np.zeros(x.size)
            if chart is None:
                return x
            start = chart(q)
            if start is None:
                return x
            _, new_jac = start
            transform = np.linalg.solve(new_jac,jac)
            h = transform@h@transform.T
            jac, g = new_jac, new_jac.T@grad
    if rotor_metric is not None:
        rotor_metric["inverse"] = jac@h@jac.T
    return x


_BOND_BRANCHES = (
    ((1,1),0), ((1,3),0), ((1,9),0), ((6,8),0), ((7,7),0), ((9,9),0),
    ((1,7),2), ((1,8),1), ((8,8),2),
)


def _bond_range(mol):
    """Confine the branch solver and density predictors to bonded starts."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    r = np.linalg.norm(np.diff(mol.atom_coords(),axis=0))
    return .65 < r/sum(COVALENT[list(mol.atom_charges())]) < 1.30


def _diatomic_state(mf):
    """Screen vacuum HF branches before moving along the bond."""
    import numpy as np
    from pyscf.scf import hf, uhf
    mol = mf.mol
    if (type(mf) not in (hf.RHF, uhf.UHF) or not mf.converged or mol.natm != 2
            or mol.charge or mol.symmetry or mol.cart or mol.has_ecp() or mol._pseudo
            or mol.nao > 20 or mol.omega or np.iscomplexobj(mf.mo_coeff)):
        return False
    elements = tuple(sorted(mol.atom_charges()))
    # Only the tested neutral ground-state branches. In particular,
    # NO has competing UHF roots at nearby lengths.
    if (elements, mol.spin) not in _BOND_BRANCHES:
        return False
    if not _bond_range(mol):
        return False
    for occ, levels in zip(np.atleast_2d(mf.mo_occ),np.atleast_2d(mf.mo_energy)):
        if (not np.all(np.isin(occ,(0,1) if mol.spin else (0,2))) or not occ.any()
                or occ.all() or not levels[occ==0].min()-levels[occ>0].max() > .05):
            return False
    if mol.spin:
        if (type(mf) is not uhf.UHF or tuple(mf.mo_occ.sum(axis=1)) != mol.nelec
                or not abs(mf.spin_square()[0]-mol.spin*(mol.spin+2)/4) < .1
                or mf._eri is None):
            return False
        # An axial rotation can have zero curvature. A negative mode
        # calls for the original branch-following Cartesian optimizer.
        return np.linalg.eigvalsh(_uhf_curvature(mf)[0])[0] >= -1.e-5
    return type(mf) is hf.RHF and mf.mo_occ.sum() == mol.nelectron


def _no_minao(mf, density):
    """Polarize the initial NO guess, without adding a field to the SCF."""
    import numpy as np
    return _polarized_minao(mf, density, np.where(mf.mol.atom_charges()==7, 1., -1.))


def _polarized_minao(mf, density, site_signs):
    """Modify the guess alone. No spin terms in the energy or gradient."""
    import numpy as np
    if density is None:
        density = mf.get_init_guess(key="minao")
    total = np.sum(density, axis=0)
    spans = mf.mol.aoslice_by_atom()[:,2:]
    sign = np.repeat(site_signs, spans[:,1]-spans[:,0])
    overlap = mf.get_ovlp()
    initial = []
    for direction, count in zip((1,-1), mf.mol.nelec):
        # A positive congruence preserves semidefiniteness. Restore the
        # electron count separately for each spin, including intersite AOs.
        w = np.sqrt(1+.5*direction*sign)
        dm = w[:,None]*total*w[None,:]
        initial.append(dm*(count/np.sum(dm*overlap)))
    return np.asarray(initial)


def _diazenyl_sites(mol):
    """Distal and H-bound nitrogen in a bent NNH radical, in that order."""
    import numpy as np
    if mol.natm != 3 or sorted(mol.atom_charges().tolist()) != [1,7,7]:
        return None
    atoms = mol.atom_coords(unit="Angstrom")
    z = mol.atom_charges()
    h = atoms[np.flatnonzero(z == 1)[0]]
    a, b = sorted(map(int, np.flatnonzero(z == 7)), key=lambda i: np.linalg.norm(h-atoms[i]))
    nn, nh = atoms[b]-atoms[a], h-atoms[a]
    r, s = np.linalg.norm(nn), np.linalg.norm(nh)
    if (1.04 <= r <= 1.35 and .91 <= s <= 1.15 and np.linalg.norm(h-atoms[b]) > 1.5
            and -.80 < np.dot(nn,nh)/(r*s) < -.15):
        return b, a
    return None


def _vinyl_sites(mol):
    """Identify the CH and CH2 sites without relying on atom order or axes."""
    import numpy as np
    if mol.natm != 5 or sorted(mol.atom_charges().tolist()) != [1,1,1,6,6]:
        return None
    z, x = mol.atom_charges(), mol.atom_coords(unit="Angstrom")
    carbon, hydrogen = np.flatnonzero(z == 6), np.flatnonzero(z == 1)
    a, b = x[carbon]
    if not 1.20 <= np.linalg.norm(a-b) <= 1.48:
        return None
    h = x[hydrogen]
    dist = np.linalg.norm(h[:,None]-x[carbon], axis=2)
    if (np.any(dist.min(axis=1) < .95) or np.any(dist.min(axis=1) > 1.22)
            or np.any(dist.max(axis=1) < 1.6)
            or np.min(np.linalg.norm(h-np.roll(h,1,axis=0),axis=1)) < 1.2):
        return None
    n = np.sum(dist <= 1.22,axis=0)
    if sorted(n.tolist()) != [1,2]:
        return None
    # The one-H carbon carries a dangling sigma orbital. Avoid collinear
    # fragments and strongly twisted geometries where that assignment fails.
    one, two = np.argsort(n)
    i, j = carbon[one], carbon[two]
    u = x[j]-x[i]
    v = h[dist[:,one] <= 1.22][0]-x[i]
    w = h[dist[:,two] <= 1.22]-x[j]
    normal = np.cross(w[0],w[1])
    norm = np.linalg.norm(normal)
    if (norm < .4 or abs(normal @ u) > .30*norm*np.linalg.norm(u)
            or abs(normal @ v) > .40*norm*np.linalg.norm(v)
            or not -.94 < u @ v / (np.linalg.norm(u)*np.linalg.norm(v)) < -.12):
        return None
    return int(i), int(j)


def _bent_formyl(mol):
    """Guard the neutral formyl tests against HOC, dissociation and linearity."""
    import numpy as np
    if mol.natm != 3 or sorted(mol.atom_charges().tolist()) != [1,6,8]:
        return False
    h,c,o = mol.atom_coords(unit="Angstrom")[np.argsort(mol.atom_charges())]
    ch, co = np.linalg.norm(h-c), np.linalg.norm(o-c)
    return (1.0 <= ch <= 1.2 and 1.1 <= co <= 1.32
            and -.75 < (h-c)@(o-c)/(ch*co) < -.30)


def _spin_weights(spin, deficits, nao):
    """Spin probabilities of a single real UHF determinant. spin = Nﾎｱ - Nﾎｲ.

    In the corresponding-orbital basis, each beta orbital has a paired
    component and an orthogonal component of squared norm deficit. Distinct
    spatial occupations cannot interfere under a spin projector. For j
    unpaired beta spins the fixed-M sector has C(spin + 2j, j) basis states.
    Its spin-S multiplicity is the difference of adjacent sector sizes.
    Permutation symmetry gives every basis state the same diagonal weight.
    """
    from math import comb, fsum, isfinite
    if spin < 0 or spin + len(deficits) > nao or any(
            not isfinite(p) or p < -1.e-10 or p > 1+1.e-10 for p in deficits):
        return None
    # At most nao - Nﾎｱ beta orbitals can leave the alpha subspace.
    limit = min(len(deficits), nao - spin - len(deficits))
    ordered = sorted(deficits, reverse=True)
    if any(p > 1.e-10 for p in ordered[limit:]):
        return None
    counts = [1.]
    for p in ordered[:limit]:
        p = min(1., max(0., p))
        counts.append(0.)
        for j in range(len(counts)-1, 0, -1):
            counts[j] = counts[j]*(1-p) + counts[j-1]*p
        counts[0] *= 1-p
    weights = [0.]*len(counts)
    for j, mass in enumerate(counts):
        n = spin + 2*j
        size = comb(n, j)
        for k in range(j+1):
            upper = comb(n, j-k-1) if j > k else 0
            weights[k] += mass*((comb(n, j-k)-upper)/size)
    # Do not rescale the weights or alter the measured spin.
    if (abs(fsum(weights)-1.) > 1.e-12 or
            abs(fsum(k*(spin+k+1)*p for k,p in enumerate(weights))-fsum(deficits)) > 1.e-10):
        return None
    return {str(spin+1+2*k): p for k,p in enumerate(weights)}


def _spin_pairs(mf, overlap):
    """Resolve UHF excess spin into occupied alpha/beta principal angles.

    For planar triatomics with s,p shells, resolve the plane-normal
    contribution only when both occupied spaces preserve reflection.
    """
    import numpy as np
    m = mf.mol
    a,b = [c[:,occ>0] for c,occ in zip(mf.mo_coeff,mf.mo_occ)]
    cross = a.T @ overlap @ b
    lost = np.eye(b.shape[1])-cross.T@cross
    excess = float(np.trace(lost))
    result = dict(reference=m.spin*(m.spin+2)/4, excess=excess,
                  pairDeficits=np.linalg.eigvalsh(lost)[::-1].tolist(),
                  review=bool(abs(excess) > .1))
    if m.natm != 3 or m.cart or any(m.bas_angular(i)>1 for i in range(m.nbas)):
        return result
    u,v,w = m.atom_coords()
    normal = np.cross(u-v,w-v)
    length = np.linalg.norm(normal)
    if length <= 1e-6*np.linalg.norm(u-v)*np.linalg.norm(w-v):
        return result
    unit = normal/length
    projection = np.zeros_like(overlap)
    loc = m.ao_loc_nr()
    for i in range(m.nbas):
        if m.bas_angular(i)==1:
            block = slice(loc[i],loc[i+1])
            projection[block,block] = np.kron(np.eye(m.bas_nctr(i)),np.outer(unit,unit))
    counts = []
    for orbitals in (a,b):
        q = orbitals.T @ overlap @ projection @ orbitals
        weights = np.linalg.eigvalsh(q)
        if not np.all(np.minimum(abs(weights),abs(weights-1)) < 1.e-6):
            return result
        counts.append(int(np.sum(weights>.5)))
    # q acts on occupied beta orbitals in the same basis as lost.
    result.update(normalOccupations=counts, normalExcess=float(np.trace(q@lost)))
    return result


def _check_no_pi(mf, audit):
    """Check the occupied transverse subspaces without choosing a particular pi axis."""
    import numpy as np
    m = mf.mol
    axis = m.atom_coords()[1]-m.atom_coords()[0]
    axis /= np.linalg.norm(axis)
    # The tested bases contain only s and p shells. Each p triplet
    # contributes its two components perpendicular to the bond.
    transverse = np.eye(3)-np.outer(axis,axis)
    projection = np.zeros((m.nao,m.nao))
    loc = m.ao_loc_nr()
    for i in range(m.nbas):
        if m.bas_angular(i) == 1:
            a,b = loc[i:i+2]
            projection[a:b,a:b] = np.kron(np.eye(m.bas_nctr(i)), transverse)
        else:
            require(m.bas_angular(i) == 0, "Unexpected shell on the NO doublet path")
    metric = projection @ mf.get_ovlp()
    for c, occ, eps, n in zip(mf.mo_coeff, mf.mo_occ, mf.mo_energy, (3,2)):
        require(np.all(np.isin(occ,(0,1))) and np.count_nonzero(occ)==5+n
                and eps[occ==0].min()-eps[occ>0].max() > .05,
                "Unexpected occupied space on the NO doublet path")
        a = c[:,occ>0]
        weights = np.linalg.eigvalsh(a.T @ metric @ a)
        require(np.max(abs(weights-np.r_[np.zeros(5),np.ones(n)])) < 1.e-6,
                "Lost the NO pi branch")
    excess = float(mf.spin_square()[0]-.75)
    require(np.isfinite(excess), "Nonfinite spin on the NO doublet path")
    record = audit.setdefault("noPiBranch", dict(seed="N-polarized MINAO", checked=0,
                              piElectrons=[3,2], referenceSpinSquare=.75, maxAbsSpinExcess=0.))
    record["checked"] += 1
    record["spinExcess"] = excess
    record["maxAbsSpinExcess"] = max(record["maxAbsSpinExcess"],abs(excess))


def _bond_relax(x, last, evaluate, accept, max_steps, tol, *, no_pi=False, spectrum=None, predict=None):
    """Safeguarded inverse-length interpolation with Cartesian force tests."""
    import numpy as np
    predict = spectrum if spectrum is not None else predict
    origin = x.copy()
    bond = x[3:]-x[:3]
    r0 = float(np.linalg.norm(bond))
    axis = bond/r0
    tangent = np.r_[-axis,axis]*.5
    saved = last.copy()
    calls = 0
    prev = None
    steps = 0
    previous_density = None
    r = r0
    for _ in range(2*max_steps):
        v = saved["grad"]
        # One safeguarded force refinement before a harmonic analysis.
        # A rejected refinement leaves the already converged point in place.
        final = np.max(abs(v)) <= tol
        if (steps >= max_steps or (final and
                (spectrum is None or prev is None or np.max(abs(v)) <= 2.e-9))):
            break
        g = float(v @ tangent)
        if np.max(abs(v-2*g*tangent)) > min(1.e-7,tol*.1) or abs(g)<1.e-12:
            break
        # A bounded initial trial in bohr. This trial stiffness is an
        # optimizer scale only. Subsequent steps use computed forces.
        dr = -g/max(.35,.9-1.3*g)
        if prev is not None:
            rp, gp, ep = prev
            # dE/d(-1/r) = r^2 dE/dr. Interpolate to its zero.
            slope = (r*r*g-rp*rp*gp)/(r-rp)
            if not slope>0:
                break
            h = -r*r*g/slope
            de = ep-saved["target"].e_tot
            # Fit E(u) on u in [0,1] between current and previous
            # inverse lengths using energies and both endpoint slopes.
            # Near cancellation keep the force-only secant instead.
            if abs(de)>1.e-9:
                t = (rp-r)/(rp*r)
                a = t*g*r*r
                b = 3*de - 2*a - t*gp*rp*rp
                c = a + t*gp*rp*rp - 2*de
                disc = b*b-3*a*c
                if b>0 and disc>0:
                    shift = -(rp-r)*a/(b+np.sqrt(disc))
                    if .5<shift/h<2:
                        h = shift
            dr = h*r/(rp-h) if rp>h else -g
        dr = float(np.clip(dr, -.28, .28))
        if not 0.72*r0 < r+dr < 1.35*r0 or abs(dr)<1.e-11:
            break
        trial = origin + (r+dr-r0)*tangent
        seed = None
        if predict is not None:
            dm = np.asarray(saved["mf"].make_rdm1())
            if previous_density is not None:
                # Extrapolate from accepted neighbours only. No projection
                # or change to the occupations of the converged wavefunction.
                old_r, old_dm = previous_density
                w = dr/(r-old_r)
                change = w*(dm-old_dm)
                if abs(w) <= 1.2 and np.max(abs(change)) < .15:
                    seed = dm+change
                    predict["predictions"] += 1
        e, f = evaluate(trial) if seed is None else evaluate(trial, seed)
        calls += 1
        if not no_pi and not _diatomic_state(last["mf"]):
            last.update(saved)
            break
        energy = saved["target"].e_tot
        # Near an extremum a genuine downhill step may change the energy
        # by less than roundoff. Only accept such a point as a final step.
        target = 2.e-9 if final else tol
        downhill = e < energy or (abs(e-energy) <= 8*np.spacing(abs(energy)) and g*dr < 0
                                  and np.max(abs(f)) <= target < np.max(abs(v)))
        if downhill and (not final or np.max(abs(f)) < np.max(abs(v))):
            if predict is not None:
                previous_density = r,dm
            if spectrum is not None:
                spectrum["refined"] = bool(final)
            prev = r,g,saved["target"].e_tot
            r += dr
            steps += 1
            accept(trial)
            saved = last.copy()
            if final:
                break
        else:
            last.update(saved)
            if prev is not None:
                break
            prev = r+dr,float(f @ tangent),e
    return saved["x"], calls



@lru_cache(maxsize=1)
def _internal_optimizer():
    from pathlib import Path
    path = Path(__file__).with_name("internal_opt.py")
    if not path.is_file():
        return None
    if __package__:
        from .internal_opt import minimise, InvalidChart
        return minimise, InvalidChart
    import runpy
    module = runpy.run_path(str(path))
    return module["minimise"], module["InvalidChart"]


def _oxygenated_radical(mol):
    """Require a single CH3 group at one end of a C-C-O or C-O-O chain."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    z = mol.atom_charges()
    if sorted(z) not in ([1,1,1,6,6,8], [1,1,1,6,8,8]):
        return False
    x = mol.atom_coords()
    r = COVALENT[z]
    scaled = np.linalg.norm(x[:,None] - x, axis=2) / (r[:,None] + r)
    scaled[np.diag_indices(len(z))] = np.inf
    if scaled.min() < .72:
        return False
    adjacent = scaled <= 1.25
    degree = adjacent.sum(axis=1)
    if sorted(degree) != [1,1,1,1,2,4] or not np.all(degree[z == 1] == 1):
        return False
    site = degree.argmax()
    return bool(z[site] == 6 and adjacent[site, z == 1].all()
                and np.any((z == 8) & (degree == 1)))


def _occupied_overlap_bound(left, cross, metric):
    """Upper bound on the best minimum occupied overlap in the entire trial AO span."""
    import numpy as np
    # A trial occupied block is S^(-1/2) Q with Q.T Q = I. Restricting
    # the right factor to Q cannot increase the smallest singular value
    # of the wide old-occupied by new-AO projection (equal occupations).
    try:
        w, u = np.linalg.eigh(metric)
        if not np.all(np.isfinite(w)) or w[0] <= 1.e-6 * w[-1]:
            return None
        proj = cross @ (u / np.sqrt(w))
        if not np.isfinite(proj).all():
            return None
        return min([1.] + [float(np.linalg.svd(c.T @ proj, compute_uv=False)[-1])
                           for c in left if c.shape[1]])
    except np.linalg.LinAlgError:
        return None


def _occupied_transport(previous, current, cross):
    """Resolve apparent occupied-space loss into basis motion and mixing.

    Full orthonormal MOs put the cross-geometry AO overlap in Euclidean
    coordinates. Its polar factor removes contraction but is not unique
    near rank loss. Never use the transported score to clear a raw alert.
    """
    import numpy as np
    left, lo = previous
    right, ro = current
    n = cross.shape[0]
    if (cross.shape != (n,n) or left.shape != right.shape or left.shape != (2,n,n)
            or lo.shape != ro.shape or lo.shape != (2,n)
            or any(not np.isrealobj(x) or not np.isfinite(x).all()
                   for x in (left,right,cross,lo,ro))):
        return None
    worst = None
    minimum = transported = 1.
    for spin, (l, r, a, b) in enumerate(zip(left,right,lo,ro)):
        if (not np.isin(a, (0,1)).all() or not np.isin(b, (0,1)).all()
                or a.sum() != b.sum() or a.sum() == 0):
            return None
        a, b = a > 0, b > 0
        x = l.T @ cross @ r
        u, s, vt = np.linalg.svd(x, full_matrices=False)
        if s[-1] < 1.e-6 or s[0] > 1.+1.e-8:
            return None
        minimum = min(minimum, float(s[-1]))
        q = (u @ vt)[a][:,b]
        transported = min(transported, float(np.linalg.svd(q, compute_uv=False)[-1]))
        _, sigma, vh = np.linalg.svd(x[a][:,b], full_matrices=False)
        if worst is None or sigma[-1] < worst["raw"]:
            # For the worst new occupied vector, 1 - sigma^2 is the
            # sum of loss outside the old AO span and old virtual weight.
            w = x[:,b] @ vh[-1]
            worst = dict(raw=float(sigma[-1]), spin=("alpha","beta")[spin],
                         outsideOldSpan=max(0.,float(1.-w@w)),
                         oldVirtualWeight=float(w[~a]@w[~a]))
    return dict(**worst, polarMinimum=transported, basisMinimum=minimum)


def _grid_torque(x, gradient):
    """Rigid rotation component of the full Cartesian derivative, for diagnosis."""
    import numpy as np
    xyz = x.reshape(-1,3)
    rel = xyz-xyz.mean(0)
    tau = np.cross(rel,gradient.reshape(-1,3)).sum(0)
    inertia = np.eye(3)*(rel**2).sum() - rel.T @ rel
    rot = np.cross(np.linalg.pinv(inertia) @ tau,rel)
    return dict(torqueHa=tau.tolist(),maxRotationHaBohr=float(abs(rot).max()))


def _stationary_rks(mf, initial, kernel, stats):
    """Keep the converged density for a small, unshifted RKS force trial.

    A final undamped fixed-point step can amplify the residual. Use F[D]
    from the accepted iteration instead, diagonalizing within occupied and
    virtual blocks separately for the energy-weighted gradient density.
    """
    import numpy as np
    from pyscf.dft.rks import RKS
    from pyscf.scf.diis import CDIIS
    m = mf.mol
    if (type(mf) is not RKS or m.symmetry or m.cart or m.omega or m._pseudo
            or mf.DIIS is not CDIIS or mf.diis is not True or not mf.conv_check
            or mf.level_shift or mf.damp or callable(mf.check_convergence)):
        return float(kernel(mf, dm0=initial, cache_stats=stats))
    callback = mf.callback
    bound = min(5.e-7, np.sqrt(mf.conv_tol), mf.conv_tol_grad or np.inf)
    snapshot = {}
    def capture(env):
        if env["scf_conv"] and env["mf"] is mf and env["mol"] is m:
            snapshot.update({k:env[k] for k in ("dm","s1e","fock","cycle","e_tot","last_hf_e")})
            require(np.array_equal(env["fock"], env["h1e"]+env["vhf"]), "Modified RKS Fock")
        if callback is not None:
            callback(env)
    saved = {k:vars(mf)[k] for k in ("callback","conv_check","conv_tol_grad") if k in vars(mf)}
    try:
        mf.callback, mf.conv_check, mf.conv_tol_grad = capture, False, bound
        energy = float(kernel(mf, dm0=initial, cache_stats=stats))
    finally:
        for name in ("callback","conv_check","conv_tol_grad"):
            if name in saved:
                setattr(mf, name, saved[name])
            else:
                vars(mf).pop(name, None)
    if not mf.converged:
        return energy
    require(snapshot and snapshot["cycle"]+1 == mf.cycles and energy == snapshot["e_tot"]
            and abs(energy-snapshot["last_hf_e"]) < mf.conv_tol and _isolated_rks(mf, min_gap=0.),
            "Unverified final RKS iteration")
    D, S, F = (snapshot[k] for k in ("dm","s1e","fock"))
    require(np.max(abs(F-F.T)) < 1.e-10 and abs(np.einsum("ij,ji",D,S)-m.nelectron) < 1.e-9,
            "Invalid final RKS density or Fock")
    occ = mf.mo_occ
    eps, C = mf.canonicalize(mf.mo_coeff, occ, fock=F)
    # The optimizer keeps its stricter gap test for switching to Cartesian
    # coordinates. A sign change here would invalidate the occupied space.
    require(np.isfinite(eps).all() and eps[occ==0].min() > eps[occ==2].max(),
            "Inverted RKS occupations")
    for coeff in (mf.mo_coeff, C):
        norm = float(np.linalg.norm(mf.get_grad(coeff, occ, F)))
        delta = float(np.linalg.norm(mf.make_rdm1(coeff,occ)-D))
        require(norm < bound and delta < 1.e-10 and
                np.max(abs(coeff.T@S@coeff-np.eye(len(occ)))) < 1.e-9,
                "Final RKS stationarity check failed")
    mf.mo_energy, mf.mo_coeff = eps, C
    stats["stationaryRKS"] = dict(orbitalGradient=norm, gradientTolerance=float(bound), densityChange=delta)
    return energy


def _isolated_rks(mf, min_gap=1.e-3):
    """An isolated integer-occupied singlet for an internal geometry trial."""
    import numpy as np
    from pyscf.dft.rks import RKS
    if (type(mf) is not RKS or not mf.converged or mf.mol.spin or mf.mol.charge
            or not np.isrealobj(mf.mo_coeff)):
        return False
    e, n = mf.mo_energy, mf.mo_occ
    return bool(np.isfinite(e).all() and np.all(np.isin(n, (0.,2.)))
                and n.sum() == mf.mol.nelectron and np.any(n==0) and np.any(n==2)
                and e[n==0].min()-e[n==2].max() > min_gap)


def _radical_hydride(mol):
    """Bent XH2 radicals only. Three-coordinate centres have a separate inversion test."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    z = mol.atom_charges()
    if (tuple(sorted(z)),mol.spin) not in (((1,1,6),2), ((1,1,7),1)):
        return False
    x = mol.atom_coords()
    v = x[z==1] - x[z!=1]
    length = np.linalg.norm(v, axis=1)
    ratio = length / (COVALENT[1] + COVALENT[z.max()])
    if not np.all((ratio >= .75) & (ratio <= 1.23)):
        return False
    u = v / length[:,None]
    return bool(-.94 < u[0] @ u[1] < .20)


def _three_coordinate_radical(mol):
    """Well separated ligands around one three-coordinate radical centre."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    if mol.natm != 4 or mol.charge or os.getenv("AETHER_UHF_INVERSION") == "off":
        return False
    z = mol.atom_charges()
    kind = (tuple(sorted(z)), mol.spin)
    if kind not in (((1,1,1,6),1), ((1,1,6,8),2), ((1,1,7,8),1), ((1,1,6,9),1)):
        return False
    x = mol.atom_coords()
    centre = int(np.flatnonzero((z == 6) | (z == 7))[0])
    outer = np.flatnonzero(np.arange(4) != centre)
    vec = x[outer] - x[centre]
    r = np.linalg.norm(vec,axis=1)
    bond = COVALENT[z[outer]] + COVALENT[z[centre]]
    if not np.all((r >= .75*bond) & (r <= 1.23*bond)):
        return False
    i,j = np.triu_indices(3,1)
    if not np.all(np.linalg.norm(vec[i]-vec[j], axis=1) >
                  1.35*(COVALENT[z[outer[i]]]+COVALENT[z[outer[j]]])):
        return False
    unit = vec/r[:,None]
    # Stay in the nearly planar chart with explicit out-of-plane motion.
    cosines = (unit@unit.T)[i,j]
    if not (np.all((cosines > -.88) & (cosines < .1))
            and np.arccos(cosines).sum() > 6.0):
        return False
    # Reflection can trap a planar triplet carbonyl or CH2F at an
    # inversion saddle. Never nudge the supplied coordinates to choose
    # a side. Leave near-planar starts on the ordinary Cartesian route.
    if mol.spin == 2 or 9 in z:
        return bool(abs(np.linalg.det(unit)) > .05)
    return True


def _connected_hydride(mol):
    """Unambiguous saturated covalent graph for small gas-phase RHF modes."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    z = mol.atom_charges()
    # Restrict the search to validated backbones. In particular a chain
    # with two pyramidal N centres can relax to a different conformer
    # even with excellent orbital continuity along the whole path.
    heavy = tuple(sorted(z[z != 1]))
    if not 4 <= mol.natm <= 6 or heavy not in ((6,), (7,), (6,8), (7,8), (8,8)):
        return False
    x = mol.atom_coords()
    r = COVALENT[z]
    ratio = np.linalg.norm(x[:,None]-x[None,:],axis=2)/(r[:,None]+r[None,:])
    np.fill_diagonal(ratio,np.inf)
    if np.any(ratio < .75) or np.any((ratio > 1.23) & (ratio < 1.35)):
        return False
    links = ratio <= 1.23
    degree = links.sum(axis=1)
    if degree.sum() != 2*(mol.natm-1) or np.any(degree != np.where(z == 1, 1, 10-z)):
        return False
    reached = np.arange(mol.natm)==0
    for _ in range(mol.natm-1):
        reached |= links[reached].any(axis=0)
    return bool(reached.all())


def _torsion_chain(mol):
    """Four connected sites, one proper torsion, well-defined bond angles."""
    import numpy as np
    from pyscf.data.radii import COVALENT
    if mol.natm != 4 or mol.spin or mol.charge:
        return False
    z = mol.atom_charges()
    if not np.any(z==1) or not np.isin(z, (1,6,7,8,9)).all():
        return False
    xyz = mol.atom_coords()
    r = COVALENT[z]
    lengths = np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)/(r[:,None]+r[None,:])
    np.fill_diagonal(lengths, np.inf)
    # Avoid ambiguous graphs near a bond cutoff. The full chart also
    # verifies the rank on each step and can return to Cartesian BFGS.
    if np.any(lengths < .75) or np.any((lengths > 1.23) & (lengths < 1.35)):
        return False
    bonds = lengths <= 1.23
    degree = bonds.sum(axis=1)
    if sorted(degree) != [1,1,2,2] or any(degree[z==1] != 1):
        return False
    middle = np.flatnonzero(degree==2)
    # A short central link may be a stiff multiple bond. Keep the
    # Cartesian metric in that case.
    if lengths[tuple(middle)] < .95:
        return False
    for j in middle:
        a, b = xyz[bonds[j]]-xyz[j]
        if abs(a@b) >= .90*np.linalg.norm(a)*np.linalg.norm(b):
            return False
    return True


def _rotation_chart(x0, metric, scale=65.):
    """Separate the three soft rotations of a molecule on a finite DFT grid."""
    import numpy as np
    from scipy.spatial.transform import Rotation
    xyz = x0.reshape(-1,3)
    centre = xyz.mean(0)
    a = xyz-centre
    axes = np.cross(np.eye(3)[:,None,:], a).reshape(3,-1)
    _, s, vt = np.linalg.svd(axes, full_matrices=True)
    if s[-1] <= .15*s[0]:
        return None
    # Keep translations and every internal displacement in the complement.
    b = vt[3:]
    # A 65 rad/unit scale gives a ~0.04 rad initial trial at 1e-5 Ha
    # torque. It affects conditioning only. Bound the local chart below.
    h = np.eye(x0.size)
    h[3:,3:] = b @ metric @ b.T
    h = (h+h.T)*.5

    def map_step(q):
        w = scale*q[:3]
        # Keep the perturbation to the rotational basis below half
        # the smallest initial singular value, including soft bends.
        if np.linalg.norm(w) > .40 or np.linalg.norm(q[3:]) > min(.60, .5*s[-1]):
            return None
        r = Rotation.from_rotvec(w).as_matrix()
        rel = (a + (q[3:] @ b).reshape(-1,3)) @ r.T
        x = (centre+rel).ravel() if q.any() else x0
        def pullback(g):
            derivative = g.reshape(-1,3)
            torque = np.cross(rel,derivative).sum(0)
            # Transposed left Jacobian of the rotation-vector exponential.
            t = np.linalg.norm(w)
            u = np.cross(w,torque)
            c1 = .5-t*t/24 if t < 1.e-4 else (1-np.cos(t))/t**2
            c2 = 1./6-t*t/120 if t < 1.e-4 else (t-np.sin(t))/t**3
            angular = torque - c1*u + c2*np.cross(w,u)
            return np.concatenate((scale*angular,b @ (derivative @ r).ravel()))
        return x, pullback
    return h, map_step


def _rotation_relax(x0, last, evaluate, accept, chart, max_steps, tol):
    """Return the last accepted Cartesian state, including after a chart exit."""
    import numpy as np
    from scipy.optimize import minimize

    class Finished(Exception):
        pass

    accepted = last.copy()
    trials = 0
    h, move = chart

    def value(q):
        nonlocal trials
        step = move(q)
        if step is None:
            raise Finished
        x, pullback = step
        trials += int(not np.array_equal(last["x"], x))
        energy, grad = evaluate(x)
        return energy, pullback(grad)

    def commit(q):
        nonlocal trials
        x, _ = move(q)
        trials += int(not np.array_equal(last["x"], x))
        accept(x)
        accepted.update(last)
        if np.max(abs(last["grad"])) <= tol:
            raise Finished

    try:
        minimize(value, np.zeros_like(x0), method="BFGS", jac=True, callback=commit,
                 options=dict(maxiter=max_steps, gtol=tol*.1, hess_inv0=h))
    except Finished:
        pass
    last.update(accepted)
    return accepted["x"], trials


def optimize(mol, solve, max_steps, assets=None, correlated=None, audit=None, *, bond_metric=False,
             dimer_metric=False, diatomic=False, no_pi=False, gradient_tol=3.e-5, spectrum=None,
             internal=False, refine_uhf=False, rotation_task=None, try_bent=False, torsion_ks=False,
             mp2_chart=False, dimer_spectrum=False, rhf_chart=False, rotor_pair=False, path_metric=False,
             path_memory=None, path_dimer=False):
    """Minimize E(R) and test Cartesian forces. Record only accepted steps."""
    import numpy as np
    from scipy.optimize import minimize

    last = {}
    trajectory = []
    accepted_dm = None
    # SCF converges before the line search decides whether to keep a point.
    # Save only the accepted occupied spaces and bounded predictor history.
    # Do not retain a trial's integrals or a second mean-field object.
    checkpoint = None
    path_seed = None
    candidate = _bent_chart(mol) if try_bent and audit is not None else None
    hydride = audit is not None and audit.get("uhfBranch", {}).get("hydrideChart", False)
    rotor_active = False
    dimer_path = False

    def evaluate(x, seed=None):
        nonlocal path_seed
        if not np.array_equal(last.get("x"), x):
            m = mol.set_geom_(x.reshape(-1, 3), unit="Bohr", inplace=False)
            if checkpoint is not None and path_seed is not None:
                # A different trial was evaluated without an accept callback.
                # Restore the branch reference as well as the initial density.
                path_memory.last, path_memory.signature, entries = checkpoint
                path_memory.history.entries[:] = entries
                old_dm = path_seed.copy()
            else:
                old_dm = (accepted_dm.copy() if accepted_dm is not None else
                          last["mf"].make_rdm1() if last else None)
                if checkpoint is not None:
                    path_seed = old_dm.copy()
            if dimer_path:
                # Flat intermolecular modes are sensitive to the electronic
                # residual even when consecutive energies already agree.
                mf, _ = solve(m, old_dm, orbital_limit=min(1.e-8, .01*gradient_tol))
            elif seed is None:
                mf, _ = solve(m, old_dm)
            else:
                mf, _ = solve(m, seed, fallback_dm=old_dm)
            target = correlated(mf) if correlated else mf
            stationary = None
            if getattr_static(mf, "_aether_fit", None) is not None and not correlated:
                derivative = solve.gradient(mf).ravel()
            else:
                grad = gradient_driver(target)
                if hasattr(grad, "grid_response"):
                    grad.grid_response = True
                # The packed derivative spans together fit the existing full
                # tensor budget. This scratch space cannot enter last/accepted.
                stationary = ({} if not correlated and hydride
                              and "_aether_one_body" in getattr(mf, "__dict__", {}) else None)
                # Correct nearby final orbitals before the first force build.
                # The same post-gradient stationarity check still applies.
                if (rotor_active and last and abs(last["grad"]).max() < 2.e-6
                        and np.linalg.norm(last["x"]-x) < 1.e-4):
                    _rhf_force_stationarity(mf, audit)
                derivative = _checked_gradient(grad, audit, stationary=stationary).ravel()
            if (not correlated and dimer_metric and not mol.spin and 6 <= mol.natm <= 8
                    and gradient_tol <= 3.e-7 and audit is not None and audit.get("denseRHFCalls")
                    and sorted(z for z in mol.atom_charges() if z!=1) in ([7,8],[7,9],[8,8])
                    and abs(derivative).max() <= 2.*gradient_tol
                    and os.getenv("AETHER_RHF_FORCE_CHECK") != "off"
                    and _rhf_force_stationarity(mf, audit)):
                derivative = _checked_gradient(gradient_driver(mf),audit).ravel()
            # Re-evaluate the same Cartesian forces before accepting a
            # stationary endpoint. Continue relaxing if the forces changed.
            if (not correlated and refine_uhf and abs(derivative).max() <= gradient_tol and mf._eri is not None
                    and audit.get("internalUHF", {}).get("checked")
                    and _stationary_uhf_endpoint(mf, audit)):
                derivative = _checked_gradient(gradient_driver(mf), audit, stationary=stationary).ravel()
            # A small SCF energy change can hide a force error on a soft
            # open-shell branch. Check the orbitals and recompute the full
            # gradient before stopping, including an already relaxed input.
            reseeded = audit is not None and audit.get("uhfBranch", {}).get("reseeds")
            spectrum_guard = audit is not None and audit.get("uhfBranch", {}).get("analyticSpectrum")
            if (not correlated and (candidate is not None or reseeded or spectrum_guard or hydride)
                    and abs(derivative).max() <= gradient_tol
                    and _positive_uhf_trial(mf, {})
                    and _stationary_uhf_endpoint(mf, audit, report="hydrideStationarity" if hydride else "bentStationarity")):
                derivative = _checked_gradient(gradient_driver(mf), audit, stationary=stationary).ravel()
            require(np.isfinite(derivative).all(), "Nonfinite analytical gradient")
            last.update(x=x.copy(), mf=mf, grad=derivative, target=target)
        return float(last["target"].e_tot), last["grad"]

    previous = None

    def accept(x):
        nonlocal previous, checkpoint, path_seed
        energy, grad = evaluate(x)
        if path_metric and path_memory is not None:
            # History.learn appends new arrays and never edits previous ones.
            checkpoint = (path_memory.last, path_memory.signature,
                          tuple(path_memory.history.entries))
            path_seed = None
        # Only compare accepted geometries. Failed trials are not on the path.
        branch = ((audit.get("formylBranch") or audit.get("vinylBranch") or audit.get("diazenylBranch")
                   or audit.get("uksBranch") or audit.get("uhfBranch"))
                  if audit is not None else None)
        if branch is not None:
            from pyscf import gto
            ae = _molecular_scf()
            mf = last["mf"]
            sub = ae["occupied"](mf.mo_coeff, mf.mo_occ)
            if branch is audit.get("uhfBranch") and branch.get("reseeds"):
                # Test the curvature floor without computing all eigenvalues.
                # Transient spin excess is recorded separately, never removed.
                require(tuple(mf.mo_occ.sum(axis=1)) == mf.mol.nelec
                        and np.all(np.isin(mf.mo_occ, (0,1)))
                        and _positive_uhf_curvature(mf),
                        "branch-change: unstable or noninteger recovered UHF reference")
                branch["curvatureFloorHa"] = 1.e-5
            if branch is audit.get("uksBranch") or branch is audit.get("uhfBranch"):
                # Diagnostic only. Never project the spin or change occupations.
                gap = min(float(e[n==0].min() - e[n>0].max())
                          for e,n in zip(mf.mo_energy, mf.mo_occ))
                excess = abs(float(_uhf_spin(mf)[0]) - mol.spin*(mol.spin+2)/4)
                if branch.get("threeCoordinate"):
                    branch["acceptedForceMaxHaBohr"] = float(np.max(abs(grad)))
                branch["checked"] += 1
                branch["minGapHa"] = min(gap, branch.get("minGapHa",gap))
                branch["maxSpinExcess"] = max(excess, branch["maxSpinExcess"])
                if gap < 1.e-5 or excess > .1:
                    branch["reviewSpin"] = True
                    branch.setdefault("firstSpinReviewStep", len(trajectory))
            if previous is not None:
                old, left, frame = previous
                overlap = gto.intor_cross("int1e_ovlp", old, mf.mol)
                score = ae["match"](left, sub, overlap)
                branch["minOccupiedOverlap"] = min(score, branch.get("minOccupiedOverlap", 1.))
                if score < .92:
                    branch["reviewOverlap"] = True
                    try:
                        diag = _occupied_transport(frame, (mf.mo_coeff, mf.mo_occ), overlap)
                    except np.linalg.LinAlgError:
                        diag = None
                    if diag is None:
                        branch["transportUnavailable"] = True
                    elif score <= branch["minOccupiedOverlap"]:
                        branch["worstStep"] = dict(diag, step=len(trajectory))
            previous = mf.mol, sub, (mf.mo_coeff, mf.mo_occ)
        trajectory.append(dict(atoms=geometry(last["mf"].mol), energy=energy))
        if assets:
            assets.save(last["mf"], len(trajectory)-1, grad)
        if mol.verbose:
            print("Aether BFGS step %d E=%.12f max|gradient|=%.4g Ha/Bohr" %
                  (len(trajectory)-1, energy, np.max(abs(grad))), flush=True)

    x0 = mol.atom_coords().ravel()
    accept(x0)
    options = dict(gtol=gradient_tol, maxiter=max_steps)
    metric_info = {}
    rotor_pair = (rotor_pair and not correlated and not assets and dimer_metric
                  and audit is not None and audit.get("denseRHFCalls") and max_steps>=48
                  and abs(last["grad"]).max()>gradient_tol)
    stable_wide = (internal and mol.spin and audit is not None and audit.get("denseUHFCalls")
                   and (16 < mol.nao <= 24 or hydride)
                   and "vinylBranch" not in audit and "diazenylBranch" not in audit
                   and _positive_uhf_trial(last["mf"], audit))
    stable_doublet = (dimer_metric and mol.spin == 1 and audit is not None
                      and audit.get("internalUHF", {}).get("checked") and _hessian_branch(last["mf"]))
    guarded_doublet = (audit is not None and (audit.get("formylBranch", {}).get("checked")
                                or audit.get("vinylBranch", {}).get("checked")
                                or audit.get("diazenylBranch", {}).get("checked"))
                       and audit.get("internalUHF", {}).get("minCurvature", 0.) > 0.)
    recovered = audit is not None and audit.get("uhfBranch", {}).get("reseeds")
    if bond_metric and (not mol.spin or _hydride_reference(last["mf"]) or stable_doublet
                        or guarded_doublet or stable_wide or recovered):
        import scipy
        if np.lib.NumpyVersion(scipy.__version__) >= "1.12.0":
            metric = _bond_metric(mol, last["grad"], dimer_ref=last["mf"] if dimer_metric else None,
                                  info=metric_info, rotor=rotor_pair)
            if metric is not None and recovered:
                # Bound only the first descent direction. Preserve transverse
                # compliance and keep the initial metric positive definite.
                step = metric @ last["grad"]
                size = np.linalg.norm(step.reshape(-1,3),axis=1).max()
                if size > .10:
                    metric -= (1.-.10/size)*np.outer(step,step)/(last["grad"]@step)
            if metric is not None and audit is not None and "uksBranch" in audit:
                scale = _uks_metric_scale(last["mf"], metric @ last["grad"])
                audit["uksBranch"]["initialScale"] = scale
                metric = None if scale is None else scale*metric
            if metric is not None:
                options["hess_inv0"] = metric
    if path_metric:
        import scipy
        if np.lib.NumpyVersion(scipy.__version__) >= "1.12.0":
            # A disconnected hydrogen-bonded pair has soft relative motion.
            # Use the existing flexible chart only on an isolated HF branch.
            ref = None
            if (path_dimer and path_memory is not None and not mol.spin
                    and 4 <= mol.natm <= 6 and os.getenv("AETHER_PATH_DIMER") != "off"
                    and os.getenv("AETHER_RHF_DIMER_OPT") != "cartesian"
                    and _hessian_branch(last["mf"])):
                ref = last["mf"]
            metric = _bond_metric(mol, last["grad"], dimer_ref=ref, info=metric_info)
            if metric is not None and "groups" not in metric_info:
                # Translate trial structures as a whole so that stiff core
                # orbitals are not displaced by an arbitrary centre drift.
                # P H P.T has the same curvature on internal displacements.
                # Restore the translation subspace to keep BFGS positive definite.
                mass = mol.atom_mass_list(isotope_avg=True)
                move = np.broadcast_to(mass/mass.sum(), (mol.natm, mol.natm))
                p = np.kron(np.eye(mol.natm)-move, np.eye(3))
                metric = p @ metric @ p.T + np.kron(np.ones_like(move)/mol.natm, np.eye(3))
                metric = .5*(metric+metric.T)
                # Limit only the initial proposal along the gradient.
                # Inner orbitals move on a length scale of order 1/Z bohr.
                step = metric @ last["grad"]
                norms = np.linalg.norm(step.reshape(-1,3),axis=1)
                size = max(np.max(mol.atom_charges()*norms), (.5/.35)*np.max(norms))
                if size > .5:
                    metric -= (1.-.5/size)*np.outer(step,step)/(last["grad"]@step)
                    if audit is not None:
                        audit["initialPathScale"] = float(.5/size)
                options["hess_inv0"] = metric
                metric_info["metric"] = "bond-center-of-mass"
    exploratory = 0
    if rotor_pair and "groups" in metric_info:
        rotor_active = True
        frames, exploratory, spent, record = _relax_rotor(
            x0, metric_info["groups"], evaluate, last, max_steps, gradient_tol)
        rotor_active = False
        if frames:
            trajectory.extend(frames)
            audit["optimization"] = dict(metric="dimer", coordinates="flexible-dimer",
                evaluations=exploratory+1,accepted=len(frames),rejected=exploratory-len(frames),
                rotorSearch=record)
            return last["mf"], trajectory, float(abs(last["grad"]).max()), last["target"]
        if spent:
            max_steps -= spent
            if max_steps<=0:
                raise RuntimeError("Geometry optimization did not converge: step limit")
            options["maxiter"] = max_steps
        options.pop("hess_inv0",None)
        metric_info.clear()
    chart = None
    if "groups" in metric_info:
        if (stable_doublet and os.getenv("AETHER_OH_WATER_OPT") != "cartesian"
                or not mol.spin and os.getenv("AETHER_RHF_DIMER_OPT") != "cartesian"):
            chart = _fragment_chart(x0.reshape(-1,3),metric_info["groups"])
    if dimer_spectrum and (chart is None or not _hessian_branch(last["mf"])):
        # A connected molecule may have the same elemental composition.
        # It must keep the original Cartesian optfreq starting metric.
        chart = None
        options.pop("hess_inv0", None)
        metric_info.clear()
    info = {}
    calls = 1+exploratory
    if rhf_chart:
        internal = _hessian_branch(last["mf"])
    if torsion_ks:
        # A soft dihedral can dominate a Cartesian line search. Use the
        # Lindh torsion scale only on a resolved RKS branch. A large
        # grid torque needs real rotations, outside the internal chart.
        internal = bool("hess_inv0" in options and _isolated_rks(last["mf"])
                        and _grid_torque(x0,last["grad"])["maxRotationHaBohr"] < gradient_tol)
    if internal and mol.spin:
        # Stay on the original path for a rotated initial state or a weak
        # fragment pair. Only connected radicals with an isolated determinant
        # and an established initial bond metric are eligible.
        internal = ("hess_inv0" in options and "groups" not in metric_info
                    and (stable_wide or (stable_doublet and not audit["internalUHF"]["restarts"]
                                     and audit["internalUHF"]["minCurvature"] > 0)))
    if mp2_chart and not diatomic:
        internal = "hess_inv0" in options and _hessian_branch(last["mf"])
    if internal and chart is None and not (diatomic or no_pi or (correlated and not mp2_chart)):
        backend = _internal_optimizer()
        if backend is not None:
            minimise, invalid_chart = backend
            symbols = [mol.atom_pure_symbol(i) for i in range(mol.natm)]
            accepted = last.copy()

            def value(x):
                nonlocal calls
                last.update(accepted)
                calls += int(not np.array_equal(last["x"], x.ravel()))
                energy, derivative = evaluate(x.ravel())
                if mp2_chart and last["mf"] is not accepted["mf"] and not _hessian_branch(last["mf"]):
                    raise invalid_chart
                if torsion_ks and last["mf"] is not accepted["mf"]:
                    if not _isolated_rks(last["mf"]):
                        info["internalExit"] = "electronic-state"
                        raise invalid_chart
                    # Internal coordinates cannot fix a residual rotation.
                    # Preserve the full Cartesian gradient as the stopping
                    # test and roll back before trying the Cartesian solver.
                    if (abs(derivative).max() > gradient_tol
                            and _grid_torque(x.ravel(),derivative)["maxRotationHaBohr"] >= gradient_tol):
                        info["internalExit"] = "grid-torque"
                        raise invalid_chart
                # The accepted state has already passed this test.
                if mol.spin and last["mf"] is not accepted["mf"] and not (
                        _positive_uhf_trial(last["mf"], audit) if stable_wide
                        else _hessian_branch(last["mf"])):
                    # Discard this trial, including its SCF seed.
                    raise invalid_chart
                return energy, derivative.reshape(-1, 3)

            def reference_block():
                if rhf_chart:
                    ref = accepted["mf"]
                    return ref.mol, _molecular_scf()["occupied"](ref.mo_coeff, ref.mo_occ)
                return previous[:2]

            def reachable(z):
                # Reject only certain overlap failures. Near the boundary or
                # at rank loss perform the full SCF and original overlap test.
                from pyscf import gto
                old, left = reference_block()
                new = old.set_geom_(z.reshape(-1,3), unit="Bohr", inplace=False)
                upper = _occupied_overlap_bound(left, gto.intor_cross("int1e_ovlp", old, new),
                                                new.intor_symmetric("int1e_ovlp"))
                if upper is not None and upper < .92 - 1.e-7:
                    info["screenedProposals"] = info.get("screenedProposals", 0) + 1
                    return False
                return True

            def follows_branch():
                # A large torsion can lose occupied overlap even between
                # stable determinants. Retry from the last accepted seed.
                from pyscf import gto
                ae = _molecular_scf()
                trial = last["mf"]
                if rhf_chart:
                    # Restore the last accepted determinant after a veto.
                    # The next proposal must never inherit a rejected seed.
                    if not _hessian_branch(trial):
                        info["branchRejects"] = info.get("branchRejects", 0) + 1
                        return False
                old, left = reference_block()
                cross = gto.intor_cross("int1e_ovlp", old, trial.mol)
                score = ae["match"](left, ae["occupied"](trial.mo_coeff, trial.mo_occ), cross)
                if score >= .92:
                    if rhf_chart:
                        info["minOccupiedOverlap"] = min(info.get("minOccupiedOverlap",1.),score)
                    return True
                info["overlapRejects"] = info.get("overlapRejects", 0) + 1
                return False

            def note(x, energy, derivative):
                if not np.array_equal(accepted["x"], x.ravel()):
                    accept(x.ravel())
                    accepted.update(last)

            trial_options = {"trial_ok": follows_branch} if hydride or rhf_chart else {}
            if rhf_chart or (hydride and mol.nao == 33 and os.getenv("AETHER_UHF_OVERLAP_BOUND") != "off"):
                trial_options["trial_feasible"] = reachable
            try:
                minimise(symbols, x0.reshape(-1,3), value, gmax=gradient_tol,
                         maxiter=max_steps, callback=note, **trial_options)
            except invalid_chart:
                pass  # No valid internal step. Keep the accepted SCF state.
            last.update(accepted)
            x0 = last["x"]
            if len(trajectory) > 1:
                info["coordinates"] = "redundant-internal"
                metric_info["metric"] = "lindh"
                if abs(last["grad"]).max() > gradient_tol:
                    info["cartesianRestart"] = len(trajectory)-1
                    options = dict(gtol=gradient_tol, maxiter=max_steps-len(trajectory)+1)
                    if options["maxiter"] <= 0:
                        raise RuntimeError("Geometry optimization did not converge: step limit")

    def bent_reference(mf):
        if correlated:
            # The UMP2 solver checks every determinant before evaluating
            # its correlated gradient. Its ERIs have since been repacked.
            return (audit.get("formylBranch", {}).get("checked",0) > 0
                    and audit.get("internalUHF", {}).get("minCurvature",0.) > 1.e-5)
        return _positive_uhf_trial(mf,audit)

    bent = False
    if (candidate is not None and chart is None and audit.get("denseUHFCalls")
            and abs(last["grad"]).max() > gradient_tol and bent_reference(last["mf"])):
        chart = candidate
        bent = True
        metric_info["metric"] = "bent"
    else:
        candidate = None
    if chart is not None:
        info["coordinates"] = "two-bond-angle" if bent else ("oh-water" if mol.spin else "flexible-dimer")
        dimer_path = path_metric and path_dimer and "groups" in metric_info
        accepted = last.copy()

        def trial(x):
            nonlocal calls
            # Rejecting a trial must not change the electronic starting point.
            last.update(accepted)
            moved = not np.array_equal(last["x"], x)
            calls += int(moved)
            point = evaluate(x)
            if (dimer_spectrum or dimer_path or hasattr(chart,"scales")) and moved and not _hessian_branch(last["mf"]):
                # Leave the chart from the last accepted geometry. Do not
                # pass a trial with a closing gap to the Hessian driver.
                info["dimerExit"] = "electronic-state"
                return None
            if bent and moved:
                from pyscf import gto
                old, new = accepted["mf"], last["mf"]
                if not bent_reference(new):
                    info["bentExit"] = "electronic-state"
                    return None
                ae = _molecular_scf()
                overlap = gto.intor_cross("int1e_ovlp",old.mol,new.mol)
                score = ae["match"](ae["occupied"](old.mo_coeff,old.mo_occ),
                                    ae["occupied"](new.mo_coeff,new.mo_occ),overlap)
                info["minTrialOverlap"] = min(score,info.get("minTrialOverlap",1.))
                if not score >= .92:
                    info["bentExit"] = "overlap"
                    return None
            return point

        def record(x):
            accept(x)
            accepted.update(last)

        x0 = _relax_fragments(chart, x0, trial, record, max_steps, gradient_tol,
                              groups=None if mol.spin else metric_info["groups"],
                              tight_scf=getattr(last["mf"], "conv_tol", 1.) <= 1.e-12,
                              refine_uhf=refine_uhf, bent=bent,
                              core_charges=mol.atom_charges() if dimer_path else None)
        last.update(accepted)
        candidate = None
        if abs(last["grad"]).max() > gradient_tol:
            # Restart from the last accepted point with the remaining budget.
            info["cartesianRestart"] = len(trajectory)-1
            options = dict(gtol=gradient_tol, maxiter=max_steps-len(trajectory)+1)
            if options["maxiter"] <= 0:
                raise RuntimeError("Geometry optimization did not converge: step limit")
            chart = None
    pair = audit.get("bondSCF") if audit is not None else None
    diatomic = diatomic and bond_metric and (correlated is None or mp2_chart) and _diatomic_state(last["mf"])
    cartesian_done = False
    if pair is not None and mol.spin and not diatomic:
        # Follow the Cartesian path up to the first accepted, electronically
        # stable point. Only then start a fresh bond history. SciPy reports
        # all trials (including rejected ones) when a callback requests exit.
        # Keep rejected line-search densities out of subsequent SCF seeds.
        accepted_dm = last["mf"].make_rdm1()

        def enter_bond(x):
            nonlocal accepted_dm
            accept(x)
            accepted_dm = last["mf"].make_rdm1()
            if (len(trajectory) <= max_steps and np.max(abs(last["grad"])) > gradient_tol
                    and _diatomic_state(last["mf"])):
                pair["cartesianSteps"] = len(trajectory)-1
                raise StopIteration

        entry = minimize(evaluate, x0, jac=True, method="BFGS", callback=enter_bond, options=options)
        accepted_dm = None
        calls += int(entry.nfev)-1
        if "cartesianSteps" in pair:
            x0 = last["x"]
            diatomic = True
        elif entry.success:
            evaluate(entry.x)
            cartesian_done = True
        else:
            raise RuntimeError("Geometry optimization did not converge: " + str(entry.message))
    if diatomic or no_pi:
        remaining = max_steps-pair.get("cartesianSteps", 0) if pair else max_steps
        x0, trials = _bond_relax(x0,last,evaluate,accept,remaining,gradient_tol,
                                 no_pi=no_pi,spectrum=spectrum,predict=pair)
        calls += trials
        info["coordinates"] = "inverse-distance"
        if np.max(abs(last["grad"])) > gradient_tol:
            info["cartesianRestart"] = len(trajectory)-1
            options = dict(gtol=gradient_tol, maxiter=max_steps-len(trajectory)+1)
            if options["maxiter"] <= 0:
                raise RuntimeError("Geometry optimization did not converge: step limit")
    rotor = None
    if rotation_task and "hess_inv0" in options:
        start = _grid_torque(x0,last["grad"])
        if start["maxRotationHaBohr"] > gradient_tol:
            rotor = _rotation_chart(x0,options["hess_inv0"])
        if rotor is None and rotation_task == "optfreq":
            # Preserve ordinary analytic optfreq when the chart is unnecessary.
            options.pop("hess_inv0")
    if rotor is not None and np.max(abs(last["grad"])) > gradient_tol:
        info["initialGridTorque"] = start
        metric_info["metric"] = "bond"
        x0, trials = _rotation_relax(x0,last,evaluate,accept,rotor,max_steps,gradient_tol)
        calls += trials
        info["coordinates"] = "rotation-cartesian"
        if np.max(abs(last["grad"])) > gradient_tol:
            info["cartesianRestart"] = len(trajectory)-1
            options = dict(gtol=gradient_tol, maxiter=max_steps-len(trajectory)+1)
            if options["maxiter"] <= 0:
                raise RuntimeError("Geometry optimization did not converge: step limit")
    if not cartesian_done and chart is None and (not (diatomic or no_pi or internal or rotor is not None) or np.max(abs(last["grad"])) > gradient_tol):
        result = minimize(evaluate, x0, jac=True, method="BFGS", callback=accept, options=options)
        calls += int(result.nfev)-1  # x0 is already evaluated
        if not result.success:
            raise RuntimeError("Geometry optimization did not converge: " + str(result.message))
        evaluate(result.x)
    if rotor is not None:
        info["finalGridTorque"] = _grid_torque(last["x"],last["grad"])
    if audit is not None:
        audit["optimization"] = dict(metric=metric_info.get("metric", "bond" if "hess_inv0" in options else "identity"),
            evaluations=calls, accepted=len(trajectory)-1, rejected=calls-len(trajectory), **info)
    return last["mf"], trajectory, float(np.max(abs(last["grad"]))), last["target"]


def _rhf_dipole_jacobian(mf, first):
    """Dipole response to Cartesian displacements, including moving AOs."""
    import numpy as np
    mol = mf.mol
    occ = mf.mo_coeff[:, mf.mo_occ > 0]
    n = mol.nao
    if len(first) != mol.natm or any(np.shape(u) != (3, n, occ.shape[1]) for u in first):
        return None
    dm = mf.make_rdm1()
    charges, coords = mol.atom_charges(), mol.atom_coords()
    # Use one fixed origin close to the molecule, also for charged species.
    centre = np.average(coords, axis=0, weights=charges)
    with mol.with_common_orig(centre):
        r = mol.intor('int1e_r', comp=3)
        rp = mol.intor('int1e_irp', comp=9).reshape(3, 3, n, n)
    weighted = r @ occ
    jac = np.empty((mol.natm, 3, 3))
    for atom, (_, _, start, stop) in enumerate(mol.aoslice_by_atom()):
        # The orbital derivative enters twice for two spins and two sides.
        # For a basis on the moving centre d/dR = -d/dr. Bra and ket
        # terms are equal for the real symmetric occupied density.
        jac[atom] = charges[atom] * np.eye(3)
        jac[atom] -= 4 * np.einsum('api,bpi->ab', first[atom], weighted)
        jac[atom] += 2 * np.einsum('bapq,pq->ab',rp[:,:,:,start:stop],dm[:,start:stop])
    # Translating the whole system changes mu by Q times the translation.
    # A rigid infinitesimal rotation must rotate the dipole by the same angle.
    if not np.isfinite(jac).all() or np.max(abs(jac.sum(axis=0)-mol.charge*np.eye(3))) > 2.e-7:
        return None
    mu = charges @ (coords-centre) - np.einsum('xpq,pq->x', r, dm)
    axes = np.eye(3)
    rotations = np.cross(axes[:,None,:],coords-centre)
    if np.max(abs(np.einsum('kia,iab->kb',rotations,jac)-np.cross(axes,mu))) > 2.e-7:
        return None
    return jac.reshape(-1,3)


def _pair_partial_hessian(h, energy, coeff, occupations, *, inversion=False):
    """Fixed-orbital HF Hessian from distinct atom pairs and translation."""
    import numpy as np
    from pyscf import __version__
    mol = h.mol
    # Standalone PySCF uses a name, while run() supplies per-site labels.
    bases = mol.basis.values() if isinstance(mol.basis,dict) else (mol.basis,)
    standard_basis = all(isinstance(b,str) and b.lower() == "6-31g" for b in bases)
    branch = tuple(sorted(mol.atom_charges())), mol.spin
    if mol.natm == 3:
        from pyscf import lib
        if (lib.num_threads() != 1 or branch not in (((1,6,8),1),((1,8,8),1),((1,7,8),2),
                           ((1,1,8),0),((1,8,9),0),((1,1,7),1),((1,1,6),2))
                or sys.platform != "win32" or os.getenv("AETHER_TRIAD_HESSIAN") == "off"):
            return None
    elif 4 <= mol.natm <= 6:
        from pyscf import lib
        # Single-core split-valence hydrides with one or two heavy atoms.
        # Geometry, degeneracy and reference checks stay in _vacuum_hessian.
        # Keep the full Hessian for methyl, whose degenerate partners
        # may rotate even under changes at the level of roundoff.
        extra = inversion and branch in (((1,1,6,8),2), ((1,1,7,8),1), ((1,1,6,9),1))
        if (sys.platform != "win32" or lib.num_threads() != 1
                or os.getenv("AETHER_CLUSTER_HESSIAN") == "off"
                or (not extra and branch not in (((1,1,6,8),0), ((1,1,8,8),0), ((1,1,9,9),0),
                                  ((1,1,1,8,9),0), ((1,1,1,8,8),1), ((1,1,1,1,8,8),0),
                                  ((1,1,1,7),0)))):
            return None
    elif mol.natm != 2 or branch not in _BOND_BRANCHES:
        return None
    if (__version__ != "2.15.1" or not 8 <= mol.nao <= (26 if mol.natm >= 4 else 20)
            or mol.cart or mol.omega or mol.charge or not standard_basis
            or h.base.do_disp() or h.base.do_gcp()
            or os.getenv("AETHER_PAIR_HESSIAN") == "off"
            or 8*14*mol.nao**4 > h.max_memory*1.e6*.08
            or any(k in vars(h) for k in ("hcore_generator", "get_hcore"))):
        return None
    # This replaces only the partial term. Keep every centre in the
    # coupled-perturbed response and in the dipole derivative.
    # Expand a closed shell into two identical spin densities. The exchange
    # coefficient must contract same-spin densities only.
    c = np.asarray(coeff)
    c = c.reshape(-1,mol.nao,c.shape[-1])
    occ = np.atleast_2d(occupations)
    eps = np.atleast_2d(energy)
    if len(c) == 1:
        c = np.repeat(c,2,axis=0)
        occ = np.repeat(occ*.5,2,axis=0)
        eps = np.repeat(eps,2,axis=0)
    spin = (c * occ[:,None,:]) @ c.transpose(0,2,1)
    dm = spin.sum(axis=0)
    weighted = ((c * (occ*eps)[:,None,:]) @ c.transpose(0,2,1)).sum(axis=0)
    spans = mol.aoslice_by_atom()
    ao = [slice(lo,hi) for _,_,lo,hi in spans]
    shells = [tuple(map(int,row[:2])) for row in spans]
    all_shells = (0,mol.nbas)
    core = h.hcore_generator(mol)
    # Different centres cannot differentiate the same AO. Of the 12 ordered
    # placements, four hit one pair and eight hit distinct pairs. Include
    # the 1/2 prefactor of the HF two-electron energy.
    pack = (mol.natm >= 4 and os.getenv("AETHER_PAIR_PACK") != "off")
    if pack:
        lo, hi = np.tril_indices(mol.nao)
        off = lo != hi
    def contract(a, name, shells, j, k):
        p = np.einsum("ij,kl->ijkl",dm[a,j],dm[k,:])
        p -= .5*np.einsum("sik,sjl->ijkl",spin[:,a,k],spin[:,j,:])
        p -= .5*np.einsum("sil,sjk->ijkl",spin[:,a,:],spin[:,j,k])
        if pack and name == "int2e_ipvip1":
            # Both derivatives hit the first pair. Only the undifferentiated
            # pair commutes. Count both exchange orders but each diagonal once.
            weights = p[:,:,lo,hi]
            weights[:,:,off] += p[:,:,hi[off],lo[off]]
            eri = mol.intor(name,comp=9,shls_slice=shells,aosym="s2kl")
            return np.einsum("xijt,ijt->x",eri,weights).reshape(3,3)
        eri = mol.intor(name,comp=9,shls_slice=shells)
        return np.einsum("xijkl,ijkl->x",eri,p).reshape(3,3)
    both = slice(None)
    # Off-diagonal blocks need not be symmetric in x,y. Compute each
    # unordered pair once, then reconstruct each diagonal from its row.
    out = np.zeros((mol.natm,mol.natm,3,3))
    for i,a in enumerate(ao):
        for j in range(i+1,mol.natm):
            b = ao[j]
            sa,sb = shells[i],shells[j]
            block = np.einsum("xypq,pq->xy",core(i,j),dm)
            overlap = mol.intor("int1e_ipovlpip",comp=9,shls_slice=sa+sb)
            block -= 2*np.einsum("xpq,pq->x",overlap,weighted[a,b]).reshape(3,3)
            block += 2*contract(a,"int2e_ipvip1",sa+sb+all_shells*2,b,both)
            block += 4*contract(a,"int2e_ip1ip2",sa+all_shells+sb+all_shells,both,b)
            out[i,j], out[j,i] = block, block.T
    diag = -out.sum(axis=1)
    if not np.isfinite(out).all() or np.max(abs(diag-diag.transpose(0,2,1))) > 1.e-10:
        return None
    if mol.natm == 2:
        return np.array([[-1.,1.],[1.,-1.]])[:,:,None,None] * out[0,1]
    idx = np.arange(mol.natm)
    out[idx,idx] = .5*(diag+diag.transpose(0,2,1))
    return out


def _vacuum_hessian(h, *, inversion=False):
    """Exploit translation in fixed-orbital HF derivatives, never in CPHF."""
    import numpy as np
    from pyscf import gto
    from pyscf.hessian.rhf import Hessian
    from pyscf.hessian.uhf import Hessian as UHessian
    from pyscf.scf.hf import RHF
    from pyscf.scf.uhf import UHF
    if type(h) not in (Hessian,UHessian):
        return h.kernel()
    mf, mol = h.base, h.mol
    n = mol.natm
    unrestricted = type(h) is UHessian
    # A common translation preserves each spin density separately. Only use
    # integer occupations with the requested alpha and beta electron counts.
    if unrestricted and (not mol.spin or np.ndim(mf.mo_occ) != 2 or
                         tuple(np.sum(mf.mo_occ,axis=1)) != mol.nelec):
        return h.kernel()
    # The all-centre fixed-orbital derivatives and translation-reconstructed
    # blocks can differ by ~1e-11 from cancellation in core integrals, even
    # with converged CPHF. Preserve the full derivative summation order for
    # strict response requests. IR still reuses the same first-order orbitals.
    if (mf.conv_tol_cpscf <= 1.e-11
            or os.environ.get("AETHER_HESSIAN_SUM_RULE","").lower() in ("0","false","off")
            or type(mf) is not (UHF if unrestricted else RHF) or type(mol) is not gto.Mole
            or not 2 <= n <= 6 or (mol.spin and not unrestricted) or not mf.converged or mol.has_ecp()
            or mol.pseudo or mol.symmetry or np.any(mol.atom_charges() <= 0)
            or np.iscomplexobj(mf.mo_coeff)
            or not np.all(np.isin(mf.mo_occ,[0.,1.] if unrestricted else [0.,2.]))
            or any(getattr_static(mf,k,None) is not None for k in
                   ("with_df","with_solvent","with_x2c","mm_mol","disp"))
            or any(k in vars(mf) for k in ("get_hcore","get_ovlp","get_veff","get_jk"))
            or "partial_hess_elec" in vars(h) or list(h.atmlst) != list(range(n))):
        return h.kernel()
    if n >= 3:
        # A rotation within a degenerate vibrational subspace can change the
        # reported H/D mode overlaps even when the band intensities agree.
        # Preserve the full summation order for linear polyatomics and near
        # threefold (or higher) sets of equivalent sites.
        xyz = mol.atom_coords()
        if np.linalg.svd(xyz-xyz.mean(axis=0),compute_uv=False)[1] < 1.e-6:
            return h.kernel()
        distances = np.sort(np.linalg.norm(xyz[:,None]-xyz,axis=-1),axis=1)
        same = np.max(abs(distances[:,None]-distances),axis=-1) < 1.e-6
        charges = mol.atom_charges()
        if np.any((same & (charges[:,None] == charges)).sum(axis=1) >= 3):
            return h.kernel()
    slices = mol.aoslice_by_atom()
    omit = int(np.argmax(slices[:,3]-slices[:,2]))
    keep = [a for a in range(n) if a != omit]
    original = h.partial_hess_elec
    build = h.make_h1
    restore_h1 = False
    def translated_h1(mo_coeff, mo_occ, chkfile=None, atmlst=None, verbose=None):
        # At fixed AO coefficients the complete first-order Fock matrix
        # translates rigidly with the molecule. Restore one AO derivative
        # per spin before solving the response for *all* atoms.
        if chkfile is not None or atmlst is None or list(atmlst) != list(range(n)):
            return build(mo_coeff,mo_occ,chkfile,atmlst,verbose)
        result = build(mo_coeff,mo_occ,None,keep,verbose)
        for rows in (result if unrestricted else (result,)):
            rows[omit] = -sum(rows[a] for a in keep)
        return result

    def partial(mo_energy,mo_coeff,mo_occ,atmlst,*args,**kwargs):
        nonlocal restore_h1
        if list(atmlst) != list(range(n)):
            return original(mo_energy,mo_coeff,mo_occ,atmlst,*args,**kwargs)
        options = {"inversion": True} if inversion else {}
        pair = _pair_partial_hessian(h,mo_energy,mo_coeff,mo_occ,**options)
        if pair is not None:
            if (n >= 4 and "make_h1" not in vars(h)
                    and "nuc_grad_method" not in vars(mf)
                    and os.getenv("AETHER_H1_SUM_RULE") != "off"):
                h.make_h1 = translated_h1
                restore_h1 = True
            return pair
        block = original(mo_energy,mo_coeff,mo_occ,keep,*args,**kwargs)
        # A rigid translation leaves the fixed-AO-coefficient energy and
        # overlap invariant. Both block sums vanish in Cartesian coordinates.
        # Apply this before adding the unmodified all-centre response terms.
        if (block.shape != (n-1,n-1,3,3) or not np.isfinite(block).all()
                or np.max(abs(block-block.transpose(1,0,3,2))) > 1.e-10):
            return original(mo_energy,mo_coeff,mo_occ,atmlst,*args,**kwargs)
        full = np.empty((n,n,3,3),dtype=block.dtype)
        full[np.ix_(keep,keep)] = block
        full[omit,keep] = -block.sum(axis=0)
        full[keep,omit] = -block.sum(axis=1)
        full[omit,omit] = block.sum(axis=(0,1))
        return full
    h.partial_hess_elec = partial
    try:
        return h.kernel()
    finally:
        del h.partial_hess_elec
        if restore_h1:
            del h.make_h1


def _ir_rks_orbitals(mf, h, record):
    """Capture CPKS orbitals for guesses only, never as DFT dipole derivatives."""
    import numpy as np
    from pyscf import __version__
    from pyscf.dft.rks import RKS
    from pyscf.hessian.rks import Hessian
    mol = mf.mol
    if (__version__ != "2.15.1" or type(mf) is not RKS or type(h) is not Hessian
            or "solve_mo1" in vars(h) or not mf.converged or mol.spin or mol.symmetry
            or mol.has_ecp() or mol.pseudo or mf.small_rho_cutoff > 1.e-20
            or mf.xc.lower() not in ("pbe0", "b3lyp")
            or not np.all(np.isin(mf.mo_occ, [0., 2.])) or np.iscomplexobj(mf.mo_coeff)
            or np.count_nonzero(mf.mo_occ == 0)==0 or mol.nelectron < 2
            or not mf.mo_energy[mf.mo_occ==0].min()-mf.mo_energy[mf.mo_occ>0].max() > .05
            or 8*(16*mol.nao**2+6*mol.natm*mol.nao*mol.nelectron//2) > mf.max_memory*1.e6*.2):
        return h.kernel()
    original = h.solve_mo1
    def capture(*a, **kw):
        response = original(*a, **kw)
        first = response[0]
        shape = (3, mol.nao, mol.nelectron//2)
        if (isinstance(first,(list,tuple)) and len(first)==mol.natm
                and all(np.shape(t)==shape and not np.iscomplexobj(t)
                        and np.isfinite(t).all() for t in first)):
            record['orbitals'] = first
        return response
    h.solve_mo1 = capture
    try:
        return h.kernel()
    finally:
        del h.solve_mo1


def dipole_hessian(mf):
    """Reuse the analytic RHF Hessian's own first-order orbitals for IR."""
    import numpy as np
    from pyscf.scf.hf import RHF
    h = mf.Hessian()
    if (os.environ.get('AETHER_IR_RESPONSE','').lower() in ('off','0','false')
            or type(mf) is not RHF or not mf.converged or mf.mol.spin
            or mf.mol.has_ecp() or getattr_static(mf,'with_df',None) is not None
            or not hasattr(h,'solve_mo1') or 'solve_mo1' in vars(h)
            or np.iscomplexobj(mf.mo_coeff) or not np.all(np.isin(mf.mo_occ,[0.,2.]))
            or mf.conv_tol_cpscf > 1.e-8
            or 8*(16*mf.mol.nao**2+3*mf.mol.natm*mf.mol.nao*mf.mol.nelectron//2)
                > mf.max_memory*1.e6*.2):
        return h.kernel(), None
    original = h.solve_mo1
    first = None
    def capture(*args, **kwargs):
        nonlocal first
        result = original(*args,**kwargs)
        first = result[0]
        return result
    h.solve_mo1 = capture
    try:
        matrix = _vacuum_hessian(h)
    finally:
        del h.solve_mo1
    if first is None:
        return matrix,None
    try:
        return matrix,_rhf_dipole_jacobian(mf,first)
    except (MemoryError,NotImplementedError,AttributeError):
        return matrix,None


def _displacement_symmetry(mf, o, xyz, dm, *, signed=False):
    """Find equivalent central differences for independent vacuum SCF solves."""
    import numpy as np
    from pyscf import gto
    from pyscf.scf.hf import RHF
    from pyscf.dft.rks import RKS
    from pyscf.scf.uhf import UHF
    mol = mf.mol
    unrestricted = type(mf) is UHF
    none = (False, {})
    if (os.environ.get("AETHER_DISPLACEMENT_SYMMETRY","").lower() in ("0","false","off")
            or type(mf) not in (RHF,RKS,UHF) or type(mol) is not gto.Mole
            or not mf.converged or (mol.spin and not unrestricted) or mol.symmetry or mol.has_ecp() or mol.pseudo
            or not 2 <= mol.natm <= 6 or mol.nao > 160 or np.iscomplexobj(dm)
            or o.get("device") != "cpu" or o.get("aetherSCF") != "off"
            or o.get("solvent") != "none" or o.get("ri") or o.get("newton")
            or any(k in vars(mf) for k in ("get_hcore","get_ovlp","get_veff","get_jk"))
            or any(getattr_static(mf,k,None) is not None for k in
                   ("with_df","with_solvent","with_x2c","mm_mol","disp"))
            or not np.all(np.isin(mf.mo_occ,[0.,1.] if unrestricted else [0.,2.]))
            or (type(mf) is RKS and mf.xc.upper() not in ("PBE","PBE0","B3LYP"))):
        return none
    if unrestricted:
        if (mol.spin not in (1,2) or dm.shape != (2,mol.nao,mol.nao)
                or tuple(mf.mo_occ.sum(axis=1)) != mol.nelec or o.get("guess") != "minao"
                or any(o.get(k) for k in ("spinSeed","swapAlpha","swapBeta","adaptiveSCF",
                                          "autoNewton","levelShift","damping"))
                or not abs(mf.spin_square()[0] - mol.spin*(mol.spin+2)/4) < .1):
            return none
    for occ, energy in zip(np.atleast_2d(mf.mo_occ > 0), np.atleast_2d(mf.mo_energy)):
        if (not occ.any() or occ.all() or
                not energy[~occ].min()-energy[occ].max() > .05):
            return none
    # Moving centre B by +d in a diatomic is precisely moving A by -d
    # followed by a rigid translation. The gradient's atom order is fixed.
    translate = mol.natm == 2
    planes = {}
    slices = mol.aoslice_by_atom()
    charges = mol.atom_charges()
    # Signed diagonal operations also cover half-turns and inversion, e.g.
    # molecules whose nuclei are exchanged only by reversing two axes.
    operations = [(0,), (1,), (2,)]
    if signed and not translate and type(mf) is not RKS:
        operations += [(0,1), (0,2), (1,2), (0,1,2)]
    for axes in operations:
        pos = xyz[:,axes]
        same = np.all(pos == pos[0])
        if same:
            order = np.arange(mol.natm)
        elif translate or o.get("basisMap") or o.get("customBases"):
            continue
        else:
            # Require an exact signed Cartesian reflection of the full set,
            # including species and AO bases. Do not round near-symmetries.
            reflected = xyz.copy()
            reflected[:,axes] = (pos.min(axis=0)+pos.max(axis=0))-pos
            matches = np.all(reflected[:,None,:] == xyz,axis=-1) & (charges[:,None] == charges)
            if not np.all(matches.sum(axis=1) == 1):
                continue
            order = np.argmax(matches,axis=1)
            if not np.array_equal(order[order],np.arange(mol.natm)):
                continue
            if any(mol._basis.get(mol.atom_symbol(i)) != mol._basis.get(mol.atom_symbol(j))
                   for i,j in enumerate(order)):
                continue
        # Reflect the normal coordinate only if both the sites and the
        # electronic density are invariant. A real spherical AO is a sum
        # of Cartesian monomials with the same parity along each axis.
        odd = np.array([sum(row[3].count("xyz"[axis]) for axis in axes)%2
                        for row in mol.cart_labels(fmt=False)],bool)
        if not mol.cart:
            coeff = mol.cart2sph_coeff()
            plus = np.any(coeff[~odd]!=0,axis=0)
            minus = np.any(coeff[odd]!=0,axis=0)
            if not np.all(plus ^ minus):
                continue
            odd = minus
        perm = np.concatenate([np.arange(start,stop) for start,stop in slices[order,2:]])
        sign = np.where(odd,-1.,1.)
        # Never accept cancellation of two opposite spin-density defects.
        image = dm[...,perm[:,None],perm] * sign[:,None] * sign
        if np.max(abs(image-dm)) < 1.e-12:
            planes[axes if signed else axes[0]] = order
    return translate, planes


def _isotope_spectra(mol, hess, weights):
    """Only frequencies are required for additional BO mass sets.

    In mass-weighted Cartesian coordinates the six rigid motions span the
    same space for any choice of rotation axes and origin. Complete QR
    provides its complement without diagonalizing a 3N by 3N projector.
    Project a diatomic stretch directly. Leave linear polyatomics, badly
    conditioned geometries and near-zero modes to harmonic_analysis.
    """
    import numpy as np
    from pyscf import __version__
    from pyscf.data import nist

    n = mol.natm
    if (len(weights) == 0 or not 2 <= n <= 32 or (n > 2 and len(weights) < 32)
            or __version__ != "2.15.1"
            or os.getenv("AETHER_MASS_QR") == "0" or np.iscomplexobj(hess)):
        return {}
    unit = (nist.HARTREE2J / (nist.ATOMIC_MASS*nist.BOHR_SI**2))**.5 / (
        2*np.pi*nist.LIGHT_SPEED_SI*100)
    if n == 2:
        # One stretch remains after removing three translations and two
        # rotations. Project all four Cartesian blocks, including any small
        # translational defect of a numerical Hessian, for each mass pair.
        a, b = mol.atom_coords()
        length = np.linalg.norm(a-b)
        if not .2 < length < 50.:
            return {}
        axis = (a-b)/length
        blocks = axis @ hess @ axis
        m = np.asarray(weights)
        # Unit vector in mass-weighted space, divided by sqrt(m_i) to act
        # on the unweighted Hessian. The longitudinal COM displacement is zero.
        u = np.array([1.,-1.])/m
        u /= np.sqrt((1/m).sum(axis=1))[:,None]
        vals = ((u @ blocks)*u).sum(axis=1)
        freq = np.sign(vals)*np.sqrt(abs(vals))*unit
        return {key: [float(f)] for key,f in zip(weights,freq) if np.isfinite(f) and abs(f)>=10.}
    # A fixed origin at the geometric centre is sufficient. Translation
    # columns also span the correction to any isotope's centre of mass.
    x = mol.atom_coords()
    x = x - x.mean(axis=0)
    axes = np.eye(3)
    rotations = np.cross(axes[None,:,:], x[:,None,:]).transpose(0,2,1)
    rigid = np.column_stack((np.tile(axes,(n,1)),rotations.reshape(-1,3)))
    try:
        s = np.linalg.svd(rigid[:,3:], compute_uv=False)
    except np.linalg.LinAlgError:
        return {}
    # Bound every mass-weighted rotational moment from below via the
    # minimum allowed atomic mass. Keep well clear of linear rotor cutoffs.
    if s[-1] < max(.2, 1e-4*s[0]):
        return {}
    h = hess.transpose(0,2,1,3).reshape(3*n,3*n)
    h = (h+h.T)*.5
    cache = {}
    for start in range(0,len(weights),32):
        batch = weights[start:start+32]
        mass = np.repeat(np.sqrt(batch),3,axis=1)[:,:,None]
        try:
            q = np.linalg.qr(rigid*mass,mode='complete')[0][:,:,6:] / mass
            vals = np.linalg.eigvalsh(q.transpose(0,2,1) @ h @ q)
        except np.linalg.LinAlgError:
            continue
        freq = np.sign(vals)*np.sqrt(abs(vals))*unit
        regular = np.isfinite(freq).all(axis=1) & (np.min(abs(freq),axis=1) >= 10.)
        for key, row, safe in zip(batch,freq,regular):
            if safe:
                cache[key] = row.tolist()
    return cache


def _uhf_integral_env(mol):
    # PySCF 2.15.1 leaves the last differentiated atom in the ECP
    # scratch slot after with_rinv_at_nucleus. ECPs are excluded here.
    # Compare every other entry, including origins and range separation.
    from pyscf.gto.mole import AS_RINV_ORIG_ATOM as slot
    return mol._env[:slot].tobytes(), mol._env[slot+1:].tobytes()


def _uhf_one_body(mf):
    """Return only the two static SCF operators of this exact geometry."""
    state = getattr(mf, "__dict__", {}).get("_aether_one_body")
    if state is not None:
        mol = mf.mol
        if (mol is state[0] and not mol.cart and not mol.has_ecp() and not mol._pseudo
                and "get_hcore" not in vars(mf) and "get_ovlp" not in vars(mf)
                and mol._atm.tobytes() == state[1] and mol._bas.tobytes() == state[2]
                and _uhf_integral_env(mol) == state[3]):
            return state[4], state[5]
    return None, None


def _uhf_spin(mf):
    # Recompute the spin with the current occupied orbitals, even after
    # a rotation at unchanged geometry. No spin value is cached.
    metric = _uhf_one_body(mf)[1]
    return mf.spin_square() if metric is None else mf.spin_square(s=metric)


def _hessian_branch(mf, *, triplet=False):
    """Only predict within an isolated, integer-occupied HF branch."""
    import numpy as np
    from pyscf.scf import hf, uhf
    if (type(mf) not in (hf.RHF,uhf.UHF) or not mf.converged
            or not 3 <= mf.mol.natm <= 8 or mf.mol.nao > 80 or mf.mol.has_ecp()
            or mf.mol.symmetry or np.iscomplexobj(mf.mo_coeff)):
        return False
    spin = mf.mol.spin
    if type(mf) is uhf.UHF:
        if (spin not in ((1,2) if triplet else (1,)) or tuple(mf.mo_occ.sum(axis=1)) != mf.mol.nelec
                or not abs(_uhf_spin(mf)[0]-spin*(spin+2)/4) < .1):
            return False
    elif spin:
        return False
    for occ, eps in zip(np.atleast_2d(mf.mo_occ), np.atleast_2d(mf.mo_energy)):
        if (not np.all(np.isin(occ, (0,1) if spin else (0,2))) or not np.any(occ)
                or np.all(occ) or not eps[occ==0].min()-eps[occ>0].max() > .05):
            return False
    return True


def _positive_uhf_trial(mf, audit):
    """Restrict coordinate transport to isolated, stable UHF determinants."""
    if (not _hessian_branch(mf, triplet=True) or mf._eri is None
            or mf._eri.ndim != 4):
        return False
    if not _positive_uhf_curvature(mf):
        return False
    audit["positiveUHFTrials"] = audit.get("positiveUHFTrials", 0)+1
    return True


def _positive_uhf_curvature(mf):
    import numpy as np
    h = _uhf_curvature(mf)[0]
    if not np.isfinite(h).all():
        return False
    # A factorization tests the curvature floor without an eigensystem.
    # Reject a marginal trial and retain the accepted geometry and seed.
    h.flat[::len(h)+1] -= 1.e-5
    try:
        np.linalg.cholesky(h)
    except np.linalg.LinAlgError:
        return False
    return True


def _opposite_density(center, other):
    """AO coefficient response is odd to first order. Only seed the next SCF."""
    import numpy as np
    value = other.make_rdm1()
    if (value.shape != center.shape or not np.isfinite(value).all()
            or np.linalg.norm(value-center) > .01*max(1.,np.linalg.norm(center))):
        return None
    return 2*np.asarray(center) - np.asarray(value)


def vibration(mf, o, solve, assets=None, *, dipole_response=None, inversion=False):
    import numpy as np
    from pyscf.hessian.thermo import harmonic_analysis

    started = time.perf_counter()
    def progress(done, total):
        if mf.mol.verbose:
            print("AETHER_STEP freq", done, total, time.perf_counter()-started, time.time_ns()//1_000_000, flush=True)

    if o["numericalHessian"]:
        xyz, dm = mf.mol.atom_coords(), mf.make_rdm1()
        translate, planes = _displacement_symmetry(mf, o, xyz, dm, signed=True)
        progress(0, xyz.size)
        step = .001
        evaluations = 0
        # Keep the original seed along symmetry-reduced stencils: fewer
        # independent pairs and a different pattern of correlated SCF errors.
        predict = o.get("hessianPredict") and not translate and not planes and _hessian_branch(mf)
        reuse = not planes and not translate and os.environ.get("AETHER_HF_STENCIL") != "direct"
        # The patch table cannot accelerate fewer than five atoms.
        # An empty context would still disable the packed derivative J/K
        # in _translation_gradient. Preserve the original SCF contraction
        # order, displaced densities, force checks and Hessian step.
        mol = mf.mol
        if (reuse and 3 <= mol.natm <= 4 and 13 <= mol.nao <= 22 and not mol.charge
                and mol.spin in (0,1,2) and _small_ip_enabled(mol)
                and os.getenv("AETHER_COMPACT_STENCIL") != "off"):
            from pyscf import lib
            bases = mol.basis.values() if isinstance(mol.basis,dict) else (mol.basis,)
            if (lib.num_threads() == 1 and set(mol.atom_charges()) <= {1,6,7,8,9}
                    and all(isinstance(b,str) and b.lower()=="6-31g" for b in bases)):
                reuse = False
        integral_state = {}
        def derivative(x, seed=None, prepare=False):
            nonlocal evaluations
            evaluations += 1
            m = mf.mol.set_geom_(x, unit="Bohr", inplace=False)
            displaced = (solve(m, dm) if seed is None else solve(m, seed, fallback_dm=dm))[0]
            grad = displaced.nuc_grad_method()
            if hasattr(grad, "grid_response"):
                grad.grid_response = True
            context = (mf.mol, atom, integral_state) if reuse else None
            value = _checked_gradient(grad, None, context=context).ravel()
            guess = _opposite_density(dm, displaced) if prepare and _hessian_branch(displaced) else None
            return value, guess
        def reflect(vector, axes):
            result = vector.reshape(-1,3)[planes[axes]]
            result[:,axes] *= -1
            return result.ravel()
        rows = []
        for idx in range(xyz.size):
            atom, axis = divmod(idx,3)
            mirror = next((k for k,p in planes.items() if p[atom] < atom),None)
            if translate and idx >= 3:
                rows.append(-rows[idx-3])
            elif mirror is not None:
                src = rows[3*planes[mirror][atom]+axis]
                reflected = reflect(src,mirror)
                rows.append(-reflected if axis in mirror else reflected)
            else:
                delta = np.zeros_like(xyz)
                delta.flat[idx] = step
                reverse = next((k for k,p in planes.items() if axis in k and p[atom] == atom),None)
                positive, guess = derivative(xyz+delta, prepare=predict and reverse is None)
                if reverse is not None:
                    negative = reflect(positive,reverse)
                else:
                    negative, _ = derivative(xyz-delta, guess)
                rows.append((positive-negative)/(2*step))
            progress(idx+1, xyz.size)
        raw = np.asarray(rows)
        # Before symmetrizing: resolution diagnostic, not a bound on frequency
        # errors. A symmetric truncation or SCF error can escape both checks.
        audit = dict(stepBohr=step, gradientEvaluations=evaluations,
                     symmetrySavings=2*xyz.size-evaluations,
                     maxAsymmetryHaBohr2=float(np.max(abs(raw-raw.T))),
                     maxTranslationDefectHaBohr2=float(np.max(abs(raw.reshape(-1,3,xyz.size).sum(axis=0)))))
        if integral_state:
            audit["gradientIntegrals"] = integral_state["gradientIntegrals"]
        hess = ((raw+raw.T)*.5).reshape(mf.mol.natm,3,mf.mol.natm,3).transpose(0,2,1,3)
    elif getattr_static(mf, "_aether_fit", None) is not None:
        if mf.mol.verbose:
            print("AETHER_STEP hessian analytic", flush=True)
        progress(0, 2)
        hess = solve.fitted.hessian(mf, mf._aether_fit)
        progress(1, 2)
    else:
        if mf.mol.verbose:
            print("AETHER_STEP hessian analytic", flush=True)
        progress(0, 2)
        if dipole_response is not None and dipole_response.get("predictRKS") and not o["ri"]:
            hess = _ir_rks_orbitals(mf,mf.Hessian(),dipole_response)
        elif dipole_response is not None and not o["ri"]:
            hess, dipole_response["jacobian"] = dipole_hessian(mf)
        else:
            solver = mf.Hessian()
            if o["ri"] and hasattr(solver, "auxbasis_response"):
                solver.auxbasis_response = 2
            options = {"inversion": True} if inversion else {}
            hess = _vacuum_hessian(solver, **options) if not o["ri"] else solver.kernel()
        progress(1, 2)
    require(np.isfinite(hess).all(), "Nonfinite Hessian")
    if assets and assets.extended:
        assets.extra({"hessian":hess})
    natural = mf.mol.atom_mass_list(isotope_avg=True)
    masses = natural
    if o["masses"]:
        masses = np.where(o["masses"], o["masses"], masses)
    vib = harmonic_analysis(mf.mol, hess, imaginary_freq=False, mass=masses)
    modes = []
    for freq, vector, mass in zip(vib["freq_wavenumber"], vib["norm_mode"], vib["reduced_mass"]):
        vector = vector.ravel()
        modes.append(dict(frequency=float(freq), reducedMass=float(mass),
                          displacements=(vector / np.linalg.norm(vector)).tolist()))
    result = dict(modes=modes, frequencies=[mode["frequency"] for mode in modes],
                  masses=masses.tolist(), numericalHessian=o["numericalHessian"])
    if o["numericalHessian"]:
        result["numericalHessianAudit"] = audit
    if o.get("massSets"):
        # Only the Cartesian BO Hessian is mass independent. Each isotopologue
        # needs a new centre of mass, rotational projector and normal modes.
        primary = result["frequencies"]
        require(primary and np.isfinite(primary).all(), "Invalid reference harmonic spectrum")
        cache = {tuple(masses): primary}
        if ((mf.mol.natm == 2 and len(primary)==1
                or len(o["massSets"]) >= 32 and len(primary)==3*mf.mol.natm-6)
                and min(map(abs,primary)) >= 10.):
            keys = dict.fromkeys(tuple(np.where(row,row,natural)) for row in o["massSets"])
            keys.pop(tuple(masses),None)
            cache.update(_isotope_spectra(mf.mol,hess,list(keys)))
        variants = []
        for request in o["massSets"]:
            weights = np.where(request, request, natural)
            key = tuple(weights)
            if key not in cache:
                alt = harmonic_analysis(mf.mol,hess,imaginary_freq=False,mass=weights)
                values = alt["freq_wavenumber"]
                require(len(values)==len(primary) and np.isfinite(values).all(),
                        "Check linearity and projected mode count for isotope masses")
                cache[key] = list(map(float,values))
            freq = cache[key]
            variants.append(dict(masses=weights.tolist(),frequencies=freq.copy(),
                                 imaginaryCount=sum(f<0 for f in freq)))
        result["massSeries"] = dict(naturalMasses=natural.tolist(),
            uniqueSpectra=len(cache),variants=variants)
    if not o["numericalHessian"]:
        progress(2, 2)
    return result


@lru_cache(maxsize=1)
def _stage_audit_type():
    """Cache only the implementation. Each SCF stage owns a new history."""
    if __package__:
        from .scf_control import StageAudit
        return StageAudit
    import runpy
    from pathlib import Path
    return runpy.run_path(str(Path(__file__).with_name("scf_control.py")))["StageAudit"]


@lru_cache(maxsize=1)
def _molecular_scf():
    """Reuse the worker's numerical code, never a previous job's SCF state."""
    from pathlib import Path
    import runpy
    return runpy.run_path(str(Path(__file__).with_name("aether_scf.py")))


def _response_kernel(td):
    """Keep fixed-grid AO tiles local to this response eigensolve."""
    from pyscf import dft
    mf=td._scf
    if type(mf) not in (dft.rks.RKS, dft.uks.UKS) or mf.grids.level < 1:
        td.kernel()
        return
    original=mf._numint
    cache=_molecular_scf()["GridCache"](mf)
    mf._numint=cache.ni
    try:
        td.kernel()
    finally:
        mf._numint=original
        cache.release()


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
    _response_kernel(td)
    if (not np.all(td.converged) or len(td.e) < td.nstates or not np.all(np.isfinite(td.e))
            or np.any(td.e <= 0) or len(td.xy)!=len(td.e)):
        raise RuntimeError("Excited-state eigenproblem did not converge to positive roots")
    if task!="tda":
        for x,y in td.xy:
            norm=sum(np.vdot(a,a).real-np.vdot(b,b).real for a,b in (zip(x,y) if unrestricted else [(x,y)]))
            require(np.isfinite(norm) and norm>0, "Nonpositive TD response norm. Check reference stability")
    dipoles = np.asarray(td.transition_dipole())
    require(dipoles.shape==(len(td.e),3) and np.isfinite(dipoles).all(), "Invalid transition dipoles")
    # Length gauge with energies in Hartree. PySCF has summed the spin
    # channels already. Avoid evaluating the AO integrals a second time.
    strengths = (2./3.)*np.einsum("s,sx,sx->s",td.e,dipoles.conj(),dipoles).real
    require(np.isfinite(strengths).all(), "Nonfinite oscillator strength")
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


@lru_cache(maxsize=2)
def _small_cdiis_type(local_eigh=False):
    return _molecular_scf()["_small_cdiis_type"](local_eigh)


@lru_cache(maxsize=2)
def _relative_cdiis_type(parent):
    """Give tiny commutators a relative rank test without changing their weights."""
    class RelativeCDIIS(parent):
        def extrapolate(self, nd=None):
            nd = self.get_num_vec() if nd is None else nd
            if nd < 2 or self._H is None:
                return super().extrapolate(nd)
            original = self._H
            scale = float(original.diagonal()[1:nd+1].max())
            if not 0 < scale < 1e-4:
                return super().extrapolate(nd)
            # The first row/column imposes sum(c)=1. Scale only the entire
            # Gram block, never an individual residual or the affine row.
            try:
                self._H = original.copy()
                self._H[1:nd+1,1:nd+1] /= scale
                return super().extrapolate(nd)
            finally:
                self._H = original

    return RelativeCDIIS


def _rhf_force_stationarity(mf, audit):
    """One or two Newton corrections inside the current closed-shell branch.

    Work only with the resident unscreened ERI. Check the occupied-virtual
    residual after recanonicalization, before computing the stopping force.
    """
    import numpy as np
    from scipy.linalg import expm
    from pyscf.scf.hf import RHF

    if (type(mf) is not RHF or not _hessian_branch(mf) or mf._eri is None
            or mf._eri.ndim != 4 or mf.mol.nao > 20 or mf._eri.dtype != np.float64
            or 8*mf.mol.nao**4 > .01*mf.mol.max_memory*1.e6):
        return False
    start = time.perf_counter()
    occ, c = mf.mo_occ, mf.mo_coeff
    ia, iv = np.flatnonzero(occ==2), np.flatnonzero(occ==0)
    hcore = mf.get_hcore()
    def build(co):
        dm = mf.make_rdm1(co, occ)
        veff = mf.get_veff(mf.mol, dm)
        f = mf.get_fock(h1e=hcore, vhf=veff, dm=dm)
        return f, float(mf.energy_tot(dm, hcore, veff))
    f, energy = build(c)
    g = c[:,iv].T@f@c[:,ia]
    first = norm = float(np.linalg.norm(g))
    if norm <= 1.e-10:
        return False
    eri = mf._eri
    # dF_ai/dX_bj = gap + 4(ai|bj) - (ab|ij) - (aj|bi).
    kernel = (4*eri-eri.transpose(0,2,1,3)-eri.transpose(0,2,3,1)).reshape(c.shape[0]**2,-1)
    for iteration in (1,2):
        v, o = c[:,iv], c[:,ia]
        t = np.kron(v.T,o.T)
        h = (np.kron(v.T@f@v, np.eye(len(ia))) - np.kron(np.eye(len(iv)), o.T@f@o)
             + t@kernel@t.T)
        h = (h+h.T)*.5
        require(np.isfinite(norm) and np.linalg.eigvalsh(h)[0]>1.e-5,
                "Unresolved RHF endpoint curvature")
        delta = np.linalg.solve(h,-g.ravel()).reshape(g.shape)
        require(np.linalg.norm(delta)<.001,"Unsafe RHF stationary correction")
        k = np.zeros((len(occ),len(occ)))
        k[np.ix_(iv,ia)] = delta
        c = c@expm(k-k.T)
        f, trial = build(c)
        eps, c = mf.canonicalize(c,occ,f)
        g = c[:,iv].T@f@c[:,ia]
        new = float(np.linalg.norm(g))
        require(new<norm and trial<=energy+64*np.spacing(abs(energy)),
                "RHF force stationarity did not improve")
        norm, energy = new, trial
        if norm <= 1.e-10:
            break
    f, energy = build(c)
    norm = float(np.linalg.norm(c[:,iv].T@f@c[:,ia]))
    require(norm <= 1.e-10 and min(eps[iv])-max(eps[ia]) > .05,
            "Recheck the electronic branch at the RHF force threshold")
    mf.mo_coeff, mf.mo_energy, mf.e_tot = c, eps, energy
    stats = audit.setdefault("rhfForceStationarity", dict(steps=0,seconds=0.,maxInitial=0.,maxFinal=0.))
    stats.update(steps=stats["steps"]+iteration, seconds=stats["seconds"]+time.perf_counter()-start,
                 maxInitial=max(first,stats["maxInitial"]), maxFinal=max(norm,stats["maxFinal"]))
    return True


def _rhf_spin_mode(mf, dm):
    """Small real RHF to UHF stability matrix at a fixed geometry.

    Opposite alpha/beta rotations cancel the Coulomb response. Contract
    exchange on the symmetric density change for each virtual/occupied
    pair. The eigenvalues follow the PySCF triplet response convention.
    """
    import numpy as np
    c, occ = mf.mo_coeff, mf.mo_occ
    v, o = c[:,occ==0], c[:,occ==2]
    f = mf.get_fock(dm=dm)
    t = np.kron(v.T, o.T)
    eri = mf._eri
    exchange = (eri.transpose(0,2,1,3) + eri.transpose(0,2,3,1)).reshape(t.shape[1],-1)
    h = (np.kron(v.T@f@v, np.eye(o.shape[1]))
         - np.kron(np.eye(v.shape[1]), o.T@f@o) - t@exchange@t.T)
    return (h + h.T) * .5


def _uhf_trial_operators(mf, hcore):
    """AO pair blocks and the Fock matrix of a fresh stationary-point trial."""
    import numpy as np
    n = mf.mol.nao
    eri = mf._eri
    if (type(eri) is not np.ndarray or eri.dtype != np.float64
            or eri.shape != (n,n,n,n) or not eri.flags.c_contiguous
            or n > 24 or 8*n**4 >= .025*mf.mol.max_memory*1.e6):
        return None, None
    # One contiguous gather for each permutation. Flatten (ij|kl) in
    # the existing lower-triangle order, including each diagonal once.
    a = eri.reshape(-1)
    i, j = np.tril_indices(n)
    left = (i*n*n+j)[:,None]*n
    exchange = a[left+(i*n*n+j)]
    exchange += a[left+(j*n*n+i)]
    ij = i*n+j
    coulomb = a[ij[:,None]*n*n+ij]
    fock = mf.get_fock(h1e=hcore, dm=mf.make_rdm1())
    return (i, j, coulomb, exchange), fock


def _uhf_curvature(mf, hcore=None, *, pairs=None, fock=None):
    """Small real UHF internal orbital Hessian, spin-major (virtual,occupied)."""
    import numpy as np
    from pyscf import ao2mo
    n = mf.mol.nao
    if hcore is None:
        hcore = _uhf_one_body(mf)[0]
    # A rotation vo produces dD = vo + ov. Coulomb couples both spins,
    # while exchange only acts on the rotating spin.
    # dD is symmetric in both AO pairs. Store each off-diagonal
    # coefficient as vo+ov, but include the diagonal only once.
    if pairs is None:
        eri = ao2mo.restore(1, mf._eri, n)
        i, j = np.tril_indices(n)
        coulomb = eri[i[:,None],j[:,None],i,j]
        exchange = eri[i[:,None],i,j[:,None],j] + eri[i[:,None],j,j[:,None],i]
    else:
        i, j, coulomb, exchange = pairs
    if fock is None:
        fock = mf.get_fock(h1e=hcore, dm=mf.make_rdm1())
    products, blocks = [], []
    for c, occ, f in zip(mf.mo_coeff, mf.mo_occ, fock):
        o, v = c[:,occ>0], c[:,occ==0]
        t = (v[i,:,None]*o[j,None,:] + v[j,:,None]*o[i,None,:]).reshape(len(i), -1)
        t[i == j] *= .5
        t = t.T
        products.append(t)
        blocks.append(np.kron(v.T@f@v, np.eye(o.shape[1]))
                      - np.kron(np.eye(v.shape[1]), o.T@f@o) - t@exchange@t.T)
    t = np.vstack(products)
    h = 2*t@coulomb@t.T
    split = len(products[0])
    h[:split,:split] += blocks[0]
    h[split:,split:] += blocks[1]
    return h+h.T, split


def _stationary_uhf_endpoint(mf, audit, *, report="internalUHF", target=1.e-9,
                             positive_hessian=None, pairs=None, initial_fock=None):
    """Resolve small residuals amplified by soft positive orbital curvature.

    This is an extra stationarity check for a converged, ordinary UHF
    determinant. Never cross a saddle or change the occupied space by Aufbau.
    """
    import numpy as np
    from pyscf.scf.stability import _rotate_mo

    start = time.perf_counter()
    occ = mf.mo_occ
    f = initial_fock
    if f is None:
        f = mf.get_fock(h1e=_uhf_one_body(mf)[0], dm=mf.make_rdm1())
    initial = energy = float(mf.e_tot)
    residual = mf.get_grad(mf.mo_coeff, occ, f)
    norm = first = float(np.linalg.norm(residual))
    steps = 0
    for _ in range(3):
        if norm <= target:
            break
        if positive_hessian is not None:
            h, split = positive_hessian
            positive_hessian = None
        else:
            # Canonicalization changed the orbitals. Rebuild the Fock
            # from their density, reusing only the AO integrals.
            h, split = (_uhf_curvature(mf) if pairs is None else
                        _uhf_curvature(mf, pairs=pairs))
            require(np.isfinite(norm) and np.linalg.eigvalsh(h)[0] > 1.e-5,
                    "UHF endpoint needs review: unresolved soft orbital mode")
        # _uhf_curvature returns the energy Hessian, twice the Jacobian of F_vo.
        step = np.linalg.solve(h, -2. * residual)
        require(np.linalg.norm(step) < .005, "Unsafe UHF endpoint correction")
        c = np.array([_rotate_mo(u, o, v) for u, o, v in
                      zip(mf.mo_coeff, occ, (step[:split], step[split:]))])
        dm = mf.make_rdm1(c, occ)
        core = _uhf_one_body(mf)[0]
        if core is None:
            core = mf.get_hcore()
        vhf = mf.get_veff(mf.mol, dm)
        f = mf.get_fock(h1e=core, vhf=vhf, dm=dm)
        trial = float(mf.energy_tot(dm, core, vhf))
        eps, c = mf.canonicalize(c, occ, f)
        residual = mf.get_grad(c, occ, f)
        new = float(np.linalg.norm(residual))
        require(new < norm and trial <= energy + 32*np.spacing(abs(energy)),
                "UHF endpoint correction failed to improve stationarity")
        steps += 1
        norm, energy = new, trial
        mf.mo_coeff, mf.mo_energy, mf.e_tot = c, eps, energy
    # Check the residual from the returned canonical orbitals before
    # the caller evaluates the final forces.
    f = mf.get_fock(h1e=_uhf_one_body(mf)[0], dm=mf.make_rdm1())
    norm = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, occ, f)))
    require(norm <= target, "UHF endpoint orbital residual did not converge")
    if not steps:
        return False
    # f was just built from the returned canonical orbitals.
    final_h = (_uhf_curvature(mf) if pairs is None else
               _uhf_curvature(mf, pairs=pairs, fock=f))
    curvature = float(np.linalg.eigvalsh(final_h[0])[0])
    require(curvature > 1.e-5, "UHF endpoint lost positive internal curvature")
    info = audit.setdefault(report, {})
    info["minCurvature"] = min(info.get("minCurvature", curvature), curvature)
    info["endpointChecks"] = info.get("endpointChecks", 0) + 1
    info["endpointResidual"] = norm
    info["endpointInitialResidual"] = first
    _record_stage(audit, dict(name="UHF-stationarity", cycles=steps, energyHa=energy,
                  converged=True, seconds=time.perf_counter()-start, orbitalGradient=norm,
                  deltaHa=energy-initial))
    return True


def _ump2_eris(solver):
    """Reuse the alpha half transform for aa and ab in conventional UMP2."""
    import numpy as np
    from pyscf import __version__, mp, scf
    if (__version__ != "2.15.1" or type(solver) is not mp.ump2.UMP2
            or type(solver._scf) is not scf.uhf.UHF or "ao2mo" in vars(solver)
            or not solver._scf.converged or solver.mo_coeff is not solver._scf.mo_coeff):
        return None
    eri = solver._scf._eri
    n = solver.mol.nao
    pairs = n*(n+1)//2
    if (not isinstance(eri, np.ndarray) or eri.dtype != np.float64 or
            eri.shape != (pairs*(pairs+1)//2,) or not eri.flags.c_contiguous
            or any(c.dtype != np.float64 for c in solver.mo_coeff)
            or any(not 0 < o < m for o, m in zip(solver.get_nocc(), solver.get_nmo()))):
        return None
    from pyscf.ao2mo import incore
    previous = half = None
    def transform(coeffs):
        nonlocal previous, half
        # _make_eris owns the in-core/out-of-core decision and the occupied
        # and virtual slices after freezing. Never keep a second half tensor.
        if previous is None or previous[0] is not coeffs[0] or previous[1] is not coeffs[1]:
            half = None
            previous = coeffs[:2]
            half = incore.half_e1(eri, coeffs, compact=True)
        sym, _, mo, bounds = incore._conc_mos(coeffs[2], coeffs[3], True)
        return incore._ao2mo.nr_e2(half, mo, bounds, aosym='s4', mosym=sym)
    return mp.ump2._make_eris(solver, solver.mo_coeff, ao2mofn=transform, verbose=solver.verbose)


def _conventional_mp2(mf, frozen):
    """Skip the optional density-fitting lookup only on plain HF references."""
    from pyscf import __version__, mp, scf
    if (__version__ == "2.15.1" and getattr_static(mf, "with_df", None) is None
            and "remove_soscf" not in vars(mf)):
        if type(mf) is scf.hf.RHF:
            return mp.mp2.RMP2(mf, frozen=frozen)
        if type(mf) is scf.uhf.UHF:
            return mp.ump2.UMP2(mf, frozen=frozen)
    return mp.MP2(mf, frozen=frozen)


def _declare_scf_defaults(mf, derivatives):
    """Only for fresh, undecorated private CPU references in run()."""
    from pyscf import __version__
    if __version__ != "2.15.1" or type(mf).__module__ not in (
            "pyscf.scf.hf", "pyscf.scf.uhf", "pyscf.scf.rohf", "pyscf.scf.ghf",
            "pyscf.dft.rks", "pyscf.dft.uks"):
        return
    # An absent option triggers SCF.__getattr__ and loads the whole PySCF
    # registry. Declare only the library's actual defaults. None preserves
    # functional-dependent gCP selection. Never change a class or descriptor.
    missing = object()
    for name in (("gcp", "with_x2c") if derivatives else ("gcp",)):
        if getattr_static(mf, name, missing) is missing:
            setattr(mf, name, None)
            mf._keys = mf._keys | {name}


class _IntegralFailure(RuntimeError):
    """The requested integral kernel could not complete a consistent surface."""


def run(spec, *, verbose=4, assets=None):
    try:
        return _run_job(spec, verbose=verbose, assets=assets)
    except _IntegralFailure as exc:
        # Restart from the input, never splice two force surfaces. Do not
        # overwrite checkpoint history when an external owner manages it.
        if assets or (spec.get("pyscf") or {}).get("integrals") != "fitted":
            raise
        if verbose:
            print("Restarting with conventional integrals.", flush=True)
        retry = dict(spec, pyscf=dict(spec["pyscf"], integrals="conventional"))
        result = _run_job(retry, verbose=verbose)
        result["execution"]["integralFallback"] = str(exc)
        return result


def _run_job(spec, *, verbose=4, assets=None):
    o = validate(spec)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[name] = str(spec["cores"])

    import numpy as np
    from pyscf import __version__, gto, lib, scf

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
    strict_tol = o["hessianSCFGradTol"]
    if strict_tol:
        strict_report = dict(gradientTolerance=strict_tol, energyTolerance=o["convTol"],
                             verifiedSolves=0, maxOrbitalGradient=0., maxAbsDeltaHa=0.,
                             predicted=0, resets=0)
        execution["hessianSCF"] = strict_report
    scf_cycles = 0

    def step(energy):
        nonlocal scf_cycles
        scf_cycles += 1
        if verbose:
            print("AETHER_STEP scf", scf_cycles, float(energy), flush=True)

    StageAudit = _stage_audit_type()
    # Only use the grid cache with ordinary fixed-geometry PySCF KS stages.
    # The Aether controller already has its own stage-local AO cache.
    cache_ks = (o["aetherSCF"]=="off" and method in DFT and method not in ("custom-xc","b2plyp")
                and o["device"]!="gpu" and o["solvent"]=="none"
                and not (o["sgx"] or o["x2c"] or o["newton"] or o["swapAlpha"] or o["swapBeta"]))
    use_seed = (o["aetherSCF"]=="off" and (cache_ks or method in ("rhf","uhf") or method in OPEN_POST)
                and o["guess"]=="minao" and not ecp
                and (not mol.charge or (__version__=="2.15.1" and method not in DFT))
                and not (o["newton"] or o["x2c"] or o["ri"] or o["sgx"] or o["spinSeed"]
                         or o["swapAlpha"] or o["swapBeta"]) and o["solvent"]=="none"
                and o["device"]!="gpu")
    if o["aetherSCF"]!="off" or cache_ks or use_seed:
        ae=_molecular_scf()
    # Limit the new path to small hydrogen-bearing radicals. Larger or
    # heavy-atom-only systems need separate electronic stability checks.
    doublet_path = (task=="opt" and method=="uhf" and spin==1 and not mol.charge
                    and 3 <= mol.natm <= 4 and nao <= 15
                    and 1 in mol.atom_charges() and np.count_nonzero(mol.atom_charges()>1) <= 2
                    and o["aetherSCF"]=="auto" and o["guess"]=="minao"
                    and o["device"]=="cpu" and o["solvent"]=="none"
                    and basis in ("sto-3g","6-31g") and set(mol.atom_charges()) <= {1,6,7,8,9}
                    and not (mol.cart or mol.symmetry or mol._pseudo or ecp or strict_tol or assets
                             or o["customBases"] or o["basisMap"] or o["ri"] or o["autoRI"]
                             or o["x2c"] or o["spinSeed"] or spec.get("recovered")
                             or spec.get("autoRetry") or "guess" in (spec.get("pyscf") or {}))
                    and os.getenv("AETHER_PATH_METRIC") != "off"
                    and os.getenv("AETHER_DOUBLE_PATH") != "off")
    if o["aetherSCF"]!="off":
        memory=ae["PathMemory"]() if task in ('opt','optfreq') else None
        if doublet_path:
            memory.geometry_response = True
        precision='reference' if method in POST else 'response' if task!='sp' or o['analyticGradient'] else 'energy'
    # Select the integral kernel once. The molecule, SCF controls, optimizer,
    # accepted-state history and final force checks belong to the same job.
    def build(m):
        if ghf:
            mf = scf.GHF(m)
            mf.with_soc = o["soc"]
        elif method in DFT:
            from pyscf import dft
            mf = dft.UKS(m) if unrestricted else dft.RKS(m)
            mf.xc = o["functional"] if method == "custom-xc" else DFT[method]
            if method == "custom-xc":
                # Resolve the entire expression before the first SCF iteration.
                dft.libxc.parse_xc(mf.xc)
            mf.grids.level = o["grid"]
        else:
            mf = scf.UHF(m) if unrestricted else scf.ROHF(m) if rohf else scf.RHF(m)
        mf.chkfile = None
        return mf

    fitted = None
    if (o["integrals"] == "fitted" and o["aetherSCF"] == "off"
            and o["device"] != "gpu" and o["solvent"] == "none"
            and not (ghf or rohf or o["x2c"] or o["newton"] or o["adaptiveSCF"]
                     or o["levelShift"] or o["damping"] or o["spinSeed"] or o["swapAlpha"]
                     or o["swapBeta"] or o["stability"] != "none" or spec.get("recovered")
                     or o["numericalHessian"] or strict_tol or (assets and assets.pending))
            and (method not in POST or method in ("mp2","scs-mp2","sos-mp2")
                 and task == "sp" and not o["analyticGradient"] and not (assets and assets.extended))):
        if __package__:
            from . import fitted as kernel
        else:
            from pathlib import Path
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            try:
                import fitted as kernel
            finally:
                sys.path.pop(0)
        if kernel.supported(build(mol)):
            fitted = kernel
    if o["integrals"] == "fitted" and fitted is None:
        execution["integralFallback"] = "Unsupported fitted settings, using conventional integrals"
    if fitted:
        # Specialized HF orbital rotations use the conventional Fock operator.
        use_seed = cache_ks = False

    def fitted_gradient(mf):
        try:
            gradient = np.asarray(fitted.gradient(mf, mf._aether_fit, "accurate"))
        except (RuntimeError, np.linalg.LinAlgError) as error:
            raise _IntegralFailure("Fitted gradient failed") from error
        require(gradient.shape == (mf.mol.natm, 3) and np.isfinite(gradient).all(),
                "Invalid fitted force array")
        return gradient

    # Use the same internal stability guard as for finite differences. Restrict
    # optimization to tested neutral doublets and unseeded CPU calculations.
    local_doublet = (task in ("sp","opt") and method=="uhf" and spin==1 and use_seed
              and sys.platform=="win32" and spec["cores"]==1 and __version__=="2.15.1"
              and not mol.charge and basis in ("sto-3g","6-31g") and o["device"]=="cpu"
              and "guess" not in (spec.get("pyscf") or {}) and not strict_tol
              and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                          "autoRI","customBases","basisMap"))
              and not (spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending))
              and os.getenv("AETHER_UHF_OPT")!="off" and os.getenv("AETHER_OPT_METRIC")!="identity")
    # An unpolarized guess can stall on the first geometry or a displacement.
    # Preserve explicit state preparation and the correlated Cartesian test.
    corr_formyl = (task == "opt" and method == "mp2" and spin == 1 and use_seed
                   and sys.platform == "win32" and spec["cores"] == 1 and __version__ == "2.15.1"
                   and basis == "6-31g" and nao == 20 and not mol.charge and o["device"] == "cpu"
                   and o["maxCycle"] >= 64 and o["diisSpace"] == 8 and not strict_tol
                   and 1.e-6 <= o["optGradientTol"] <= 3.e-5 and o["convTol"] <= 1.e-11
                   and "guess" not in (spec.get("pyscf") or {}) and o["stability"] == "none"
                   and not (spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending))
                   and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                              "autoRI","customBases","basisMap"))
                   and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                   and 8*nao**4 < .025*mol.max_memory*1.e6 and _bent_formyl(mol)
                   and os.getenv("AETHER_OPT_METRIC") != "identity"
                   and os.getenv("AETHER_UHF_OPT") != "off" and os.getenv("AETHER_INTERNAL_OPT") != "off"
                   and os.getenv("AETHER_MP2_CHART") != "off" and os.getenv("AETHER_BENT_UHF") != "off")
    formyl = corr_formyl or (local_doublet and basis == "sto-3g" and _bent_formyl(mol))
    small_sites = (local_doublet and nao <= 24 and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                   and 8*nao**4 < .025*mol.max_memory*1.e6)
    vinyl = _vinyl_sites(mol) if small_sites else None
    # An unpolarized NNH start can stall or converge to an orbital saddle.
    # Only the initial guess is biased. Every trial must keep the site order,
    # positive internal curvature and spin localization of this branch.
    nnh = _diazenyl_sites(mol) if small_sites and basis == "6-31g" and nao == 20 else None
    sites = vinyl or nnh
    if nnh is not None:
        execution["diazenylBranch"] = dict(checked=0, maxSpinExcess=0., sites=list(nnh),
                                           seed="distal N/NH-polarized MINAO")
    if vinyl is not None:
        execution["vinylBranch"] = dict(checked=0, maxSpinExcess=0., sites=list(vinyl),
                                        seed="CH/CH2-polarized MINAO")
    if formyl:
        execution["formylBranch"] = dict(checked=0, reseeds=0, maxSpinExcess=0.,
                                          seed="C/O-polarized MINAO")
    dense_uhf = dense_rhf = bent_spectrum = radical_modes = False
    # The two donor directions have different soft orbital rotations.
    # Only extend analytic optfreq to OH donors with the tested split-valence
    # basis. Reserve the same headroom as for wide_uhf below.
    oh_donor = (task == "optfreq" and basis == "6-31g" and nao == 24
                and 8*nao**4 < .025*mol.max_memory*1.e6
                and os.getenv("AETHER_OH_DONOR") != "off")
    opt_radical = (task in ("opt","optfreq") and method == "uhf" and spin == 1 and use_seed
                   and __version__ == "2.15.1" and o["device"] == "cpu" and not mol.charge
                   and (basis == "sto-3g" or oh_donor) and sorted(mol.atom_charges().tolist()) in
                   ([1,1,1,6,8], [1,1,1,8,8]) and not strict_tol
                   and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                              "autoRI","customBases","basisMap"))
                   and not (spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending))
                   and os.getenv("AETHER_UHF_OPT") != "off")
    # One stable doublet supplies all requested mass projections.
    # Screen before changing DIIS or following any unstable initial direction.
    oh_modes = (opt_radical and task == "optfreq" and not o["numericalHessian"]
                and sys.platform == "win32" and spec["cores"] == 1 and (nao == 13 or oh_donor)
                and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                and o["maxCycle"] >= 40 and o["diisSpace"] == 8 and o["stability"] == "none"
                and o["optGradientTol"] <= 1.e-7 and o["convTol"] <= 1.e-11
                and "guess" not in (spec.get("pyscf") or {})
                and os.getenv("AETHER_OPT_METRIC") != "identity"
                and os.getenv("AETHER_OH_WATER_OPT") != "cartesian"
                and os.getenv("AETHER_UHF_ENDPOINT") != "off"
                and os.getenv("AETHER_OPT_SPECTRUM") != "off"
                and _oh_water_contact(mol,water_donor=not oh_donor))
    opt_radical = opt_radical and (task == "opt" or oh_modes)
    # UMP2 hydrides. Keep the correlated forces and the full UHF stopping
    # test. The bond chart still checks the reference and the initial shape.
    # Leave OH on its original search path to preserve the chosen pi axis.
    ump2_opt = (task == "opt" and method == "mp2" and spin in (1,2) and use_seed
                and sys.platform == "win32" and spec["cores"] == 1 and __version__ == "2.15.1"
                and not mol.charge and basis == "6-31g" and o["device"] == "cpu"
                and o["maxCycle"] >= 40 and o["diisSpace"] == 8 and not strict_tol
                and 1.e-6 <= o["optGradientTol"] <= 3.e-5 and o["convTol"] <= 1.e-11
                and "guess" not in (spec.get("pyscf") or {}) and o["stability"] == "none"
                and not (spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending))
                and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                           "autoRI","customBases","basisMap"))
                and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                and (tuple(sorted(mol.atom_charges())),spin) in (
                    ((1,7),2), ((1,1,7),1), ((1,1,6),2), ((1,1,1,6),1))
                and os.getenv("AETHER_OPT_METRIC") != "identity"
                and os.getenv("AETHER_INTERNAL_OPT") != "off"
                and os.getenv("AETHER_MP2_CHART") != "off")
    # An unpolarized start can oscillate or settle on a sigma saddle for
    # the NO doublet. Use the guarded pi branch for ordinary UHF references,
    # including unrestricted MP2, and keep explicit state preparation intact.
    # Keep UMP2 optimization on its original path until the response and
    # line search have also been qualified near the rotational zero mode.
    fast_no = ((method == "uhf" and task in ("sp","opt") or method == "mp2" and task == "sp")
             and spin == 1
             and use_seed and sys.platform == "win32" and spec["cores"] == 1
             and __version__ == "2.15.1" and o["device"] == "cpu" and not mol.charge
             and mol.natm == 2 and sorted(mol.atom_charges()) == [7,8]
             and basis in ("sto-3g","3-21g","6-31g") and nao <= 18 and not strict_tol
             and "guess" not in (spec.get("pyscf") or {}) and not o["frozen"]
             and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                         "autoRI","customBases","basisMap"))
             and not (spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending))
             and os.getenv("AETHER_UHF_OPT") != "off" and os.getenv("AETHER_OPT_METRIC") != "identity"
             and 1.0 <= np.linalg.norm(np.diff(mol.atom_coords(unit="Angstrom"),axis=0)) <= 1.45)
    no_pi = fast_no
    spectrum = None
    stationary_ks = False
    # On strict doublet Hessians the unscaled Pulay Gram matrix can fall
    # below the absolute rank floor while the orbital residual is still
    # significant. Reuse the relative solve and audit every geometry,
    # including the initial minimum search, with the same tests.
    stencil_doublet = (
        0 < strict_tol <= 1.e-8 and method == "uhf" and spin == 1 and not mol.charge
        and use_seed and basis == "6-31g" and 3 <= mol.natm <= 4 and nao in (20,22)
        and set(mol.atom_charges()) <= {1,6,7,8,9}
        and sys.platform == "win32" and __version__ == "2.15.1" and spec["cores"] == 1
        and o["stability"] == "none" and o["diisSpace"] == 8
        and "guess" not in (spec.get("pyscf") or {})
        and not (mol.cart or mol.symmetry or mol.omega or mol._pseudo
                 or o["basisMap"] or o["customBases"] or spec.get("autoRetry")
                 or spec.get("recovered") or (assets and assets.pending))
        and 8*nao**4 < .025*mol.max_memory*1.e6
        and os.getenv("AETHER_HESSIAN_CDIIS") != "off")
    reference_space = None
    if stencil_doublet and task == "optfreq":
        execution["uhfBranch"] = dict(checked=0, maxSpinExcess=0.)

    def solve(m, dm=None, *, fallback_dm=None, orbital_limit=None):
        mf = build(m)
        if fitted:
            mf.init_guess = o["guess"]
            mf.conv_tol = o["convTol"]
            mf.max_cycle = o["maxCycle"]
            start = time.perf_counter()
            tol = min(1e-5, 1e2*mf.conv_tol**.75, np.sqrt(mf.conv_tol))
            if orbital_limit is not None:
                tol = min(tol, orbital_limit)
            if task in ("opt", "optfreq"):
                tol = min(tol, .1*o["optGradientTol"])
            # Never change the Hamiltonian between trial and accepted geometries.
            try:
                mf, field = fitted.solve(mf, dm, tol=tol, cycles=mf.max_cycle,
                                         virtuals=method in POST or task in ("tda","tddft"),
                                         energy_tol=mf.conv_tol)
                require(mf.converged and np.isfinite(mf.e_tot), "Fitted SCF failed")
            except (RuntimeError, np.linalg.LinAlgError) as error:
                raise _IntegralFailure("Fitted SCF failed") from error
            mf._aether_fit = field
            execution["scfCalls"] += 1
            execution["fitted"] = dict(fittingFunctions=int(field.coul.q), pairs=len(field.coul.i),
                tensorMB=field.coul.b.nbytes/1e6, storage=str(field.coul.b.dtype),
                nativeKernels=fitted.native_library is not None,
                cheapPoints=0, accuratePoints=execution["scfCalls"])
            execution["stages"].append(dict(name="Fitted SCF", cycles=int(mf.cycles),
                seconds=time.perf_counter()-start, energyHa=float(mf.e_tot), converged=True))
            for value in field.trace:
                step(value)
            return mf, list(field.trace)
        if o["device"] == "cpu" and not (o["x2c"] or o["sgx"] or o["ri"] or o["solvent"] != "none"):
            _declare_scf_defaults(mf, o["analyticGradient"] or task in ("freq","opt","optfreq"))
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
        if orbital_limit is not None:
            mf.conv_tol_grad = min(np.sqrt(mf.conv_tol), orbital_limit)
        if task=="opt" and method in POST:
            mf.conv_tol_grad=1e-8
        if task == "opt" and method not in POST and (diatomic or no_pi) and o["optGradientTol"] <= 1.e-6:
            # Resolve the electronic residual below the force scale.
            mf.conv_tol_grad = min(np.sqrt(mf.conv_tol), .1*o["optGradientTol"])
        if spectrum is not None:
            # Even a converged energy can leave a noticeable error in a
            # force constant. Tighten only the auxiliary orbital residual.
            mf.conv_tol_grad = min(np.sqrt(mf.conv_tol), spectrum["orbitalTarget"])
        # A near-degenerate OH-water doublet can pass the default energy
        # change test while the electronic error still exceeds that change.
        if (opt_radical and np.count_nonzero(m.atom_charges()==8)==2
                and os.getenv("AETHER_OH_WATER_OPT") != "cartesian"):
            mf.conv_tol = min(mf.conv_tol, 1.e-11)
        mf.init_guess = o["guess"]
        if strict_tol:
            # PySCF also checks an extra diagonalization after the callback
            # history ends. Keep the two original limits through that check.
            mf.conv_tol_grad = strict_tol
            residual = None
            energy_tol = mf.conv_tol
            def strict_check(env):
                nonlocal residual
                de = abs(float(env["e_tot"])-float(env["last_hf_e"]))
                norm = float(env["norm_gorb"])
                residual = (de, norm)
                return de < energy_tol and 0 <= norm < strict_tol
            mf.check_convergence = strict_check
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
        hcore = metric = None
        def capture(env):
            nonlocal macrocycles, hcore, metric
            # Geometry-local one-electron matrices only. Always rebuild
            # the two-electron potential from the final SCF density.
            if (dense_uhf or fast_no) and hcore is None and env.get("mol") is m:
                hcore, metric = env.get("h1e"), env.get("s1e")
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
            _record_stage(execution, stage_info)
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

        radical = ((strict_tol or opt_radical or formyl or sites is not None) and __version__ == "2.15.1" and type(mf) is scf.uhf.UHF
                   and spin == 1 and 3 <= m.natm <= 8 and (nao <= 16 or oh_modes or sites is not None or corr_formyl or stencil_doublet)
                   and not (ecp or m.cart or m.symmetry or m.omega or m._pseudo
                            or o["spinSeed"] or o["swapAlpha"] or o["swapBeta"])
                   and o["guess"] == "minao" and "DIIS" not in vars(mf)
                   and mf.DIIS is scf.diis.CDIIS)

        if formyl or sites is not None:
            require(radical and not gpu, "Expected a CPU UHF radical reference")
            mf.conv_tol_grad = min(np.sqrt(mf.conv_tol), 1e-8)
        if no_pi:
            require(type(mf) is scf.uhf.UHF and not gpu, "Expected a CPU UHF reference for NO")
            # MP2 energies are not stationary with respect to UHF rotations.
            if fast_no:
                mf.conv_tol_grad = min(np.sqrt(mf.conv_tol), 1e-9 if method == "mp2" else 1e-8)
            radical = True

        packed_mp2 = None
        def stage(name, initial):
            nonlocal audit, packed_mp2
            audit=StageAudit()
            start, first = time.perf_counter(), len(history)
            if verbose:
                print("AETHER_STEP device", execution["device"], execution.get("cudaDevice", -1), flush=True)
            mf.callback = capture
            stats = {}
            if initial is None and use_seed and not gpu and name=="CDIIS":
                initial=ae["_indexed_minao"](mf)
                if no_pi:
                    initial = _no_minao(mf,initial)
                elif sites is not None:
                    signs = np.zeros(m.natm)
                    signs[list(sites)] = [1.,-1.]
                    initial = _polarized_minao(mf, initial, signs)
                elif formyl:
                    z = m.atom_charges()
                    initial = _polarized_minao(mf, initial, np.where(z==6,1.,np.where(z==8,-1.,0.)))
            small = (sys.platform == "win32" and __version__ == "2.15.1" and
                     name == "CDIIS" and not gpu and spec["cores"] == 1 and nao <= 64 and
                     type(mf) in (scf.hf.RHF, scf.uhf.UHF) and
                     "DIIS" not in vars(mf) and mf.DIIS is scf.diis.CDIIS)
            if (small and (stencil_doublet or dense_uhf or dense_rhf or nnh is not None
                           or fast_no or ump2_opt
                           or corr_formyl or (spectrum is not None and nao <= 12)) and mf._eri is None
                    and 8*nao**4 < .05*m.max_memory*1.e6 and mf._is_mem_enough()):
                from pyscf import ao2mo
                # Expand one tiny s8 tensor once, not on every J/K call.
                eri8 = m.intor("int2e",aosym="s8")
                if (no_pi or ump2_opt or corr_formyl) and method == "mp2":
                    packed_mp2 = eri8  # reuse the packed tensor for the MP2 transformation
                mf._eri = ao2mo.restore(1,eri8,nao)
                if spectrum is not None:
                    spectrum["denseCalls"] += 1
                else:
                    key = "denseRHFCalls" if dense_rhf else "denseUHFCalls"
                    execution[key] = execution.get(key, 0)+1
            local_eigh = (small and use_seed and (task == "opt" or bent_spectrum or oh_modes or radical_modes) and (dense_rhf or dense_uhf)
                          and mf._eri is not None and mf._eri.ndim == 4
                          and "_eigh" not in vars(mf) and type(mf)._eigh is scf.hf.SCF._eigh
                          and hasattr(scf.hf, "_adjust_phase_")
                          and os.getenv("AETHER_OPT_LAPACK") != "off")
            if small:
                mf.DIIS = _small_cdiis_type(local_eigh)
            # For strict bent spectra, energy convergence alone may leave
            # orbital noise larger than the requested Cartesian force.
            # Resolve it before the line search, including rejected trials.
            tight_bend = small and bent_spectrum and o["optGradientTol"] < 3.e-7
            # A three-coordinate centre also needs its signed inversion
            # coordinate. Tighten the electronic residual as forces decrease.
            three_coordinate = small and radical_modes and nao in (15,22)
            if tight_bend or three_coordinate:
                target_grad = 1.e-9
                if three_coordinate:
                    # Only accepted points set the forcing scale. A rejected
                    # trial must not relax a previous SCF precision target.
                    branch = execution["uhfBranch"]
                    branch["threeCoordinate"] = True
                    scale = branch.get("acceptedForceMaxHaBohr", 1.)
                    target_grad = min(1.e-7, max(1.e-9, 1.e-3*scale))
                mf.conv_tol_grad = min(mf.conv_tol_grad or np.sqrt(mf.conv_tol), target_grad)
                execution["uhfBranch"]["trialOrbitalTarget"] = mf.conv_tol_grad
            if (radical or tight_bend or three_coordinate
                    or (small and (spectrum is not None or "bondSCF" in execution))):
                mf.DIIS = _relative_cdiis_type(mf.DIIS)
            try:
                if local_eigh:
                    mf._eigh = ae["_real_eigh"](mf._eigh)
                if cache_ks and not gpu and name in ("CDIIS","EDIIS"):
                    if stationary_ks and name == "CDIIS":
                        energy = _stationary_rks(mf, initial, ae["grid_kernel"], stats)
                    else:
                        energy = float(ae["grid_kernel"](mf,dm0=initial,cache_stats=stats))
                else:
                    energy = float(mf.kernel(dm0=initial))
            finally:
                if local_eigh and "_eigh" in vars(mf):
                    del mf._eigh
                if small or radical:
                    del mf.DIIS
            if gpu:
                cp.cuda.get_current_stream().synchronize()
            require(np.isfinite(energy), "Nonfinite SCF energy in "+name)
            row = dict(name=name, cycles=macrocycles if name=="AH-Newton" else int(getattr(mf,"cycles",None) or len(history)-first),
                       seconds=time.perf_counter()-start, energyHa=energy, converged=bool(mf.converged), **stats)
            if name in ("CDIIS","EDIIS"):
                bound = stats.get("stationaryRKS", {}).get("gradientTolerance", getattr(mf, "conv_tol_grad", None))
                check=audit.report(mf.conv_tol, bound)
                if check is not None:row["callbackAudit"]=check
            _record_stage(execution, row)
            if verbose:
                print("Aether SCF stage",name,round(energy,12),"converged" if mf.converged else "limit",flush=True)
            return energy

        if o["newton"]:
            mf = mf.newton()
        if o["adaptiveSCF"]:
            mf.max_cycle = min(20,o["maxCycle"])
        # A displaced formyl guess can stall near a weakly polarized
        # stationary direction. Reserve part of the original cycle limit
        # for one fresh polarized seed. Never restart an explicit state.
        reserve = formyl and dm is not None and mf.max_cycle >= 64
        if corr_formyl:
            # Reserve up to three steps for the orbital stationary solve.
            mf.max_cycle -= 3
        # For a stalled, unseeded formyl start, spend only the remainder
        # of the original budget on a spin-polarized MINAO density.
        recover = (dm is None and (small_sites or bent_spectrum) and "uhfBranch" in execution
                   and mf.max_cycle >= 64 and _bent_formyl(m)
                   and os.getenv("AETHER_UHF_RESEED") != "off")
        if recover or reserve:
            mf.max_cycle = 32
        energy = stage("AH-Newton" if o["newton"] else "CDIIS", dm)
        if recover:
            if not mf.converged:
                z = m.atom_charges()
                initial = _polarized_minao(mf, None, np.where(z==6,1.,np.where(z==8,-1.,0.)))
                mf.max_cycle = o["maxCycle"]-32
                execution["uhfBranch"].update(reseeds=1, seed="C/O-polarized MINAO")
                energy = stage("CDIIS", initial)
            mf.max_cycle = o["maxCycle"]
        if reserve:
            if not mf.converged:
                mf.max_cycle = o["maxCycle"]-32-(3 if corr_formyl else 0)
                execution["formylBranch"]["reseeds"] += 1
                energy = stage("CDIIS", None)
            mf.max_cycle = o["maxCycle"]
        predictor = execution.get("bondSCF", spectrum)
        if fallback_dm is not None and predictor is not None:
            if not mf.converged or not np.isfinite(energy):
                predictor["resets"] += 1
                energy = stage("CDIIS", fallback_dm)
        elif fallback_dm is not None:
            strict_report["predicted"] += 1
            if not _hessian_branch(mf) or _opposite_density(fallback_dm, mf) is None:
                # Repeat an unsuccessful or discontinuous prediction from the
                # central density, without changing the physical model.
                strict_report["resets"] += 1
                residual = None
                energy = stage("CDIIS",fallback_dm)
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
        if (dense_uhf and method == "uhf" and task in ("opt", "optfreq")
                and (execution.get("uhfBranch", {}).get("hydrideChart") or
                     oh_modes and os.getenv("AETHER_OH_TRIAL_BUFFERS") != "off")
                and spec["cores"] == 1 and sys.platform == "win32"
                and not gpu and not fallback and not o["newton"] and __version__ == "2.15.1"
                and type(mf) is scf.uhf.UHF and mf.mol is m and not m.cart
                and mf._eri is not None and mf._eri.ndim == 4 and nao <= 24
                and not m.has_ecp() and not m._pseudo and not m.omega
                and hcore is not None and metric is not None
                and hcore.shape == metric.shape == (nao, nao)
                and hcore.dtype == metric.dtype == np.float64
                and os.getenv("AETHER_UHF_ONE_BODY") != "off"):
            # The SCF callback saw these matrices at this geometry only.
            # A rejected trial takes its buffers with it. Never store a
            # density, effective potential or determinant-dependent Fock.
            # Preserve the SCF integral layout. Switching array order can
            # change the reduction order in energies and populations.
            mf._aether_one_body = (m, m._atm.tobytes(), m._bas.tobytes(),
                                   _uhf_integral_env(m), hcore.copy(order="K"),
                                   metric.copy(order="K"))
        if stencil_doublet:
            require(radical and mf._eri is not None, "Cannot check strict UHF Hessian stability")
            require(_hessian_branch(mf), "branch-change: strict Hessian requires an isolated UHF doublet")
        if oh_modes:
            require(radical and not gpu, "Expected an isolated CPU OH-water UHF reference")
        if no_pi or formyl or sites is not None or oh_modes:
            require(mf._eri is not None, "Cannot check the internal stability of the radical")
        if radical and mf._eri is not None:
            from pyscf.scf.stability import _rotate_mo
            # A private linearization for this exact SCF determinant.
            # A line search, isotope series or another job cannot see it.
            buffered = oh_modes and _uhf_one_body(mf)[0] is not None
            blocks, field = _uhf_trial_operators(mf, hcore) if buffered else (None, None)
            h, split = (_uhf_curvature(mf, hcore) if blocks is None else
                        _uhf_curvature(mf, pairs=blocks, fock=field))
            minimum = float(np.linalg.eigvalsh(h)[0])
            report = strict_report if strict_tol else execution
            info = report.setdefault("internalUHF", dict(checked=0, restarts=0))
            if minimum < -1e-5 and dm is None and not corr_formyl and not stencil_doublet:
                # Follow the unstable direction only at an unseeded initial
                # point. Never change states on a displacement or restart.
                direction = np.linalg.eigh(h)[1][:,0]
                rotated = [_rotate_mo(c, occ, step) for c, occ, step in
                           zip(mf.mo_coeff, mf.mo_occ, (direction[:split],direction[split:]))]
                start = energy
                residual = None
                energy = stage("CDIIS", mf.make_rdm1(rotated, mf.mo_occ))
                require(mf.converged and energy < start, "UHF stability restart did not lower the energy")
                info.update(restarts=1, initialCurvature=minimum, energyLoweringHa=start-energy)
                # A stability restart changes both the determinant and Hessian.
                if buffered:
                    blocks, field = _uhf_trial_operators(mf, hcore)
                h, split = (_uhf_curvature(mf) if blocks is None else
                            _uhf_curvature(mf, pairs=blocks, fock=field))
                minimum = float(np.linalg.eigvalsh(h)[0])
            require(minimum >= -1e-5, "Unstable UHF solution on numerical Hessian path" if strict_tol
                    else "Unstable UHF solution for NO" if fast_no
                    else "Unstable UHF solution during geometry optimization")
            if stencil_doublet:
                require(minimum > 1.e-5, "branch-change: unresolved strict UHF Hessian curvature")
                info["relativeCDIIS"] = True
                info["maxSpinExcess"] = max(info.get("maxSpinExcess",0.), abs(float(mf.spin_square()[0])-.75))
                if reference_space is not None:
                    # Compare every +/- displacement with the same centre,
                    # never with the preceding displaced or rejected geometry.
                    origin, left = reference_space
                    cross = gto.intor_cross("int1e_ovlp", origin, m)
                    score = ae["match"](left, ae["occupied"](mf.mo_coeff, mf.mo_occ), cross)
                    require(score >= .92, "branch-change: strict Hessian lost its occupied subspace")
                    info["displacements"] = info.get("displacements",0)+1
                    info["minDisplacedOverlap"] = min(info.get("minDisplacedOverlap",1.), score)
            info["checked"] += 1
            info["minCurvature"] = min(info.get("minCurvature",minimum),minimum)
            if oh_modes:
                # Soft rotations amplify force noise before the last step.
                # Reuse this geometry's positive orbital Hessian to make
                # energy and gradient stationary before the line search.
                require(minimum > 1.e-5 and _hessian_branch(mf),
                        "branch-change: non-isolated OH-water determinant")
                if _stationary_uhf_endpoint(mf, execution, positive_hessian=(h, split),
                                            report="waterStationarity", pairs=blocks,
                                            initial_fock=field):
                    energy = float(mf.e_tot)
        if sites is not None:
            label, identify = ("vinyl", _vinyl_sites) if vinyl else ("diazenyl", _diazenyl_sites)
            # A positive real orbital Hessian does not imply spin purity.
            # Preserve the actual Sﾂｲ and review indication on this branch.
            require(identify(m) == sites and tuple(mf.mo_occ.sum(axis=1)) == m.nelec
                    and np.all(np.isin(mf.mo_occ, (0,1))) and minimum > 0.,
                    f"branch-change: lost the stable {label} reference")
            s = mf.get_ovlp() if metric is None else metric
            da, db = mf.make_rdm1()
            spin_density = np.diag((da-db) @ s)
            slices = m.aoslice_by_atom()
            i, j = sites
            require(spin_density[slice(*slices[i,2:])].sum() >
                    spin_density[slice(*slices[j,2:])].sum(),
                    f"branch-change: {label} spin localization reversed")
            record = execution[label+"Branch"]
            record["checked"] += 1
            spin_error = abs(float(mf.spin_square(s=s)[0]) - .75)
            record["maxSpinExcess"] = max(record["maxSpinExcess"], spin_error)
        if formyl:
            if corr_formyl:
                require(minimum > 1.e-5 and np.all(np.isin(mf.mo_occ,(0,1))),
                        "branch-change: unstable or fractional UMP2 reference")
                # UMP2 energy is not variational in the reference. A small
                # UHF orbital residual can reverse the last Armijo decision.
                # Use the verified Hessian before forming energy AND forces.
                if _stationary_uhf_endpoint(mf, execution, target=1.e-11,
                                            positive_hessian=(h, split)):
                    energy = float(mf.e_tot)
            pairs = _spin_pairs(mf, mf.get_ovlp() if metric is None else metric)
            require(pairs.get("normalOccupations")==[1,1] and tuple(mf.mo_occ.sum(axis=1))==m.nelec,
                    "branch-change: lost the formyl occupied subspace")
            record = execution["formylBranch"]
            record["checked"] += 1
            record["maxSpinExcess"] = max(record["maxSpinExcess"], abs(pairs["excess"]))
        if no_pi:
            _check_no_pi(mf,execution)
        if packed_mp2 is not None:
            mf._eri = packed_mp2
        if strict_tol:
            require(residual is not None and residual[0] < energy_tol and 0 <= residual[1] < strict_tol,
                    "Missing or failed final numerical Hessian SCF residual")
            strict_report["verifiedSolves"] += 1
            strict_report["maxOrbitalGradient"] = max(strict_report["maxOrbitalGradient"], residual[1])
            strict_report["maxAbsDeltaHa"] = max(strict_report["maxAbsDeltaHa"], residual[0])
            del mf.check_convergence
        if not history or history[-1] != energy:
            history.append(energy)
        return mf, history

    def correlated(mf):
        # Optimizer energies and derivatives must refer to exactly the same model.
        if method=="casscf":
            return active_space(mf,method,o)[2]
        if method=="mp2":
            solver=_conventional_mp2(mf, o["frozen"])
            solver.kernel(eris=_ump2_eris(solver), with_t2=True)
        else:
            from pyscf import cc
            solver=cc.CCSD(mf,frozen=o["frozen"])
            solver.conv_tol=min(o["convTol"],1e-10 if task=="opt" else 1e-8)
            solver.kernel()
            require(solver.converged, "CCSD did not converge")
        require(np.isfinite(solver.e_tot),"Nonfinite correlation energy")
        return solver

    solve.fitted, solve.gradient = fitted, fitted_gradient
    opt_solver = None
    if task in ("opt", "optfreq"):
        # Retain the original displacement sequence for branch-following SCF,
        # special Hamiltonians and explicit restarts.
        open_shell = (not fitted and method == "uhf" and spin in (1,2) and o["guess"] == "minao"
                      and not (o["adaptiveSCF"] or o["autoNewton"] or o["levelShift"]
                               or o["damping"] or spec.get("recovered")))
        # Keep explicit starts and numerical Hessian stencils on their
        # original paths. Only validated one-thread CPU drivers are eligible.
        analytic_pair = (task == "optfreq" and mol.natm == 2 and not o["numericalHessian"]
                         and sys.platform == "win32" and spec["cores"] == 1
                         and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                         and "guess" not in (spec.get("pyscf") or {})
                         and (tuple(sorted(mol.atom_charges())),spin) in _BOND_BRANCHES
                         and os.getenv("AETHER_PAIR_SPECTRUM") != "off")
        if analytic_pair:
            from pyscf.data.radii import COVALENT
            length = np.linalg.norm(np.diff(mol.atom_coords(),axis=0))
            analytic_pair = bool(.65 < length/sum(COVALENT[mol.atom_charges()]) < 1.30)
        # A finite grid also exerts a small rotational torque. Precondition
        # the Cartesian search only, retaining the full grid response and
        # all force components, including those outside internal coordinates.
        plain_ks = (use_seed and method in ("pbe","pbe0","b3lyp")
                    and 3 <= mol.natm <= 4 and basis == "6-31g"
                    and set(mol.atom_charges()) <= {1,6,7,8,9} and o["grid"] >= 2
                    and sys.platform == "win32" and spec["cores"] == 1
                    and __version__ == "2.15.1" and "guess" not in (spec.get("pyscf") or {})
                    and not (spec.get("autoRetry") or spec.get("recovered")
                             or o["customBases"] or o["basisMap"] or o["autoRI"]
                             or o["adaptiveSCF"] or o["autoNewton"] or o["levelShift"] or o["damping"]))
        small_ks = plain_ks and not spin
        uks_metric = plain_ks and spin and _uks_hydride(mol, task, o)
        # Analytical isotope spectra use the same mass-independent geometry
        # with or without a mass series. Limit this extension to two H
        # sites. Soft inversion and tight grid-torque searches need
        # separate checks of the final mode shifts.
        ks_spectrum = (task == "optfreq" and small_ks and not o["numericalHessian"]
                       and np.count_nonzero(mol.atom_charges() == 1) == 2
                       and o["optGradientTol"] >= 1.e-5 and o["stability"] == "none"
                       and o["convTol"] <= 1.e-9 and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                       and os.getenv("AETHER_OPT_SPECTRUM") != "off")
        # A finite integration grid can resolve a small but persistent
        # torque. Optimize orientation along with the shape, never project
        # away the torque or change the grid to pass the force test.
        rotate = (small_ks and not o["numericalHessian"] and o["grid"] in (2,3)
                  and np.count_nonzero(mol.atom_charges()==1) == 2
                  and o["optGradientTol"] <= 1.e-6 and o["convTol"] <= 1.e-12
                  and o["stability"] == "none" and o["diisSpace"] == 8 and o["maxCycle"] >= 40
                  and os.getenv("AETHER_GRID_ROTATION") != "off"
                  and (task == "opt" or os.getenv("AETHER_OPT_SPECTRUM") != "off"))
        # Only change optimization steps. The stock UKS analytical
        # Hessian and every isotope mass projection stay independent
        # of the BFGS metric and the grid-response force search.
        ks_spectrum = ks_spectrum or (task == "optfreq" and (rotate or uks_metric))
        # An analytical BO Hessian and every requested mass projection
        # still use the converged Cartesian structure. Screen the initial
        # geometry and electronic branch inside optimize after the first SCF.
        rotor_pair = (mol.natm == 7 and basis == "sto-3g" and method == "rhf"
                      and not assets and o["optSteps"]>=48 and os.getenv("AETHER_RHF_FORCE_CHECK")!="off"
                      and os.getenv("AETHER_POLYHYDRIDE")!="off" and os.getenv("AETHER_RHF_OPT")!="off"
                      and not spin and sorted(mol.atom_charges())==[1,1,1,1,1,7,8]
                      and o["optGradientTol"]==1.e-7 and o["convTol"]<=1.e-11
                      and o["stability"]=="none" and o["maxCycle"]>=40
                      and o["diisSpace"]==8 and not mol.symmetry and not strict_tol
                      and sys.platform=="win32" and __version__=="2.15.1" and spec["cores"]==1
                      and os.getenv("AETHER_DIMER_TORSION")!="off")
        rhf_modes = (task == "optfreq" and method == "rhf" and not spin and use_seed
                     and (4 <= mol.natm <= 6 or rotor_pair) and __version__ == "2.15.1"
                     and sys.platform == "win32" and spec["cores"] == 1
                     and o["optGradientTol"] <= 1.e-7 and not o["adaptiveSCF"]
                     and os.getenv("AETHER_OPT_METRIC") != "identity"
                     and (rotor_pair or sorted(mol.atom_charges()) in ([1,1,9,9], [1,1,1,8,9], [1,1,1,1,8,8]))
                     and not (mol.symmetry or strict_tol)
                     and os.getenv("AETHER_RHF_DIMER_OPT") != "cartesian"
                     and not mol.charge and basis in ("sto-3g","6-31g")
                     and not (o["numericalHessian"] or o["autoRI"] or o["customBases"] or o["basisMap"]
                              or o["autoNewton"] or o["damping"] or o["levelShift"] or spec.get("recovered")
                              or spec.get("autoRetry") or "guess" in (spec.get("pyscf") or {}))
                     and o["stability"] == "none" and o["maxCycle"] >= 40
                     and o["convTol"] <= 1.e-11 and o["diisSpace"] == 8
                     and os.getenv("AETHER_OPT_SPECTRUM") != "off")
        use_metric = ((task == "opt" or analytic_pair or ks_spectrum or rhf_modes or oh_modes) and not ecp
                      and ((method in ("rhf","mp2") and not spin) or open_shell or small_ks or uks_metric)
                      and o["device"] == "cpu" and o["aetherSCF"] == "off"
                      and o["solvent"] == "none" and not (o["x2c"] or o["sgx"] or o["ri"]
                          or o["newton"] or o["spinSeed"] or o["swapAlpha"] or o["swapBeta"]
                          or (assets and assets.pending)))
        if uks_metric and use_metric:
            execution["uksBranch"] = dict(checked=0, maxSpinExcess=0.)
        # PySCF 2.15.1 on single-thread Windows (see small in stage).
        # Reuse one full FP64 tensor per geometry across both spin channels
        # and all SCF iterations. At 20 RHF AOs the tensor uses 1.23 MiB.
        # With up to 33 UHF AOs (9.05 MiB), reserve space for a
        # second geometry and the orbital response workspace.
        wide_uhf = (open_shell and 16 < nao <= 24 and sys.platform == "win32"
                    and __version__ == "2.15.1" and spec["cores"] == 1
                    and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                    and 8*nao**4 < .025*mol.max_memory*1.e6)
        # Selected hydrides and oxygenated radicals. Reserve room for
        # both geometries, the packed derivative and the real orbital Hessian.
        hydride_chart = (task == "opt" and open_shell and use_metric and use_seed
                         and not mol.charge and sys.platform == "win32" and spec["cores"] == 1
                         and __version__ == "2.15.1" and basis == "6-31g"
                         and ((6 <= mol.natm <= 7 and nao in (26,28)
                               and sorted(z for z in mol.atom_charges() if z != 1) in ([6,6], [6,7]))
                              or (mol.natm == 6 and nao == 33 and spin == 1
                                  and _oxygenated_radical(mol)
                                  and os.getenv("AETHER_UHF_OXYGENATED") != "off"))
                         and not (mol.symmetry or strict_tol or o["autoRI"] or o["customBases"]
                                  or o["basisMap"] or spec.get("autoRetry") or (assets and assets.pending))
                         and "guess" not in (spec.get("pyscf") or {}) and o["stability"] == "none"
                         and o["convTol"] <= 1.e-10 and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                         and 3.e-7 <= o["optGradientTol"] <= 3.e-5
                         and os.getenv("AETHER_OPT_METRIC") != "identity"
                         and os.getenv("AETHER_UHF_OPT") != "off"
                         and os.getenv("AETHER_INTERNAL_OPT") != "off"
                         and os.getenv("AETHER_UHF_HYDRIDE") != "off"
                         and 8*nao**4 < .025*mol.max_memory*1.e6 and _small_ip_enabled(mol))
        # One UHF minimum for all isotope mass sets. Keep explicit
        # starts, numerical Hessians and special Hamiltonians unchanged.
        radical_modes = (task == "optfreq" and open_shell and use_seed and basis == "6-31g"
                         and sys.platform == "win32" and __version__ == "2.15.1"
                         and spec["cores"] == 1 and o["device"] == "cpu" and not mol.charge
                         and nao in (13,15,22) and not o["numericalHessian"]
                         and not (mol.symmetry or strict_tol or o["autoRI"] or o["customBases"]
                                  or o["basisMap"] or spec.get("autoRetry") or (assets and assets.pending))
                         and "guess" not in (spec.get("pyscf") or {}) and o["stability"] == "none"
                         and o["convTol"] <= 1.e-11 and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                         and o["optGradientTol"] <= 1.e-6 and _small_ip_enabled(mol)
                         and 8*nao**4 < .025*mol.max_memory*1.e6
                         and os.getenv("AETHER_OPT_METRIC") != "identity"
                         and all(os.getenv(k) != "off" for k in ("AETHER_OPT_SPECTRUM", "AETHER_INTERNAL_OPT",
                                 "AETHER_UHF_HYDRIDE", "AETHER_UHF_OPT", "AETHER_UHF_ENDPOINT"))
                         and ((nao == 13 and _radical_hydride(mol))
                              or (nao in (15,22) and o["optGradientTol"] < 3.e-7
                                  and _three_coordinate_radical(mol))))
        hydride_chart = hydride_chart or radical_modes
        if hydride_chart:
            execution["uhfBranch"] = dict(checked=0, maxSpinExcess=0., hydrideChart=True)
        # A single mass-independent bent UHF relaxation feeds both the
        # analytical Hessian and the requested isotope projections.
        bent_spectrum = (task == "optfreq" and wide_uhf and use_seed and nao == 20
                         and not mol.charge and mol.natm == 3 and basis == "6-31g"
                         and (tuple(sorted(mol.atom_charges())),spin) in
                         (((1,6,8),1),((1,8,8),1),((1,7,8),2))
                         and not o["numericalHessian"] and o["device"] == "cpu"
                         and not (o["autoRI"] or o["customBases"] or o["basisMap"]
                                  or spec.get("autoRetry") or (assets and assets.pending))
                         and "guess" not in (spec.get("pyscf") or {})
                         and o["convTol"] <= 1.e-10 and o["stability"] == "none"
                         and (3.e-7 <= o["optGradientTol"] <= 1.e-5
                              or (not strict_tol and 1.e-7 <= o["optGradientTol"] < 3.e-7
                                  and o["convTol"] <= 1.e-11
                                  and os.getenv("AETHER_BENT_TIGHT") != "off"))
                         and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                         and os.getenv("AETHER_OPT_METRIC") != "identity"
                         and os.getenv("AETHER_UHF_OPT") != "off"
                         and os.getenv("AETHER_INTERNAL_OPT") != "off"
                         and os.getenv("AETHER_BENT_UHF") != "off"
                         and os.getenv("AETHER_OPT_SPECTRUM") != "off"
                         and _bent_chart(mol) is not None)
        use_metric = use_metric or bent_spectrum
        # The small dimer isotope Hessian can share the full precision
        # integral representation already used by an ordinary relaxation.
        water_modes = (rhf_modes and (mol.natm == 6 or rotor_pair) and nao <= 20
                       and os.getenv("AETHER_RHF_FORCE_CHECK") != "off")
        small_opt = ((task == "opt" or bent_spectrum or oh_modes or water_modes) and use_metric and use_seed
                     and not mol.charge and 3 <= mol.natm <= 8
                     and (wide_uhf or nao <= (20 if method == "rhf" else 16))
                     and basis in ("sto-3g", "6-31g") and not strict_tol
                     and set(mol.atom_charges()) <= {1,6,7,8,9}
                     and not (o["customBases"] or o["basisMap"] or o["autoRI"]
                              or spec.get("autoRetry") or "guess" in (spec.get("pyscf") or {})))
        dense_uhf = (sites is not None or hydride_chart or
                     small_opt and open_shell and os.getenv("AETHER_UHF_OPT") != "off")
        dense_rhf = (small_opt and method == "rhf" and not spec.get("recovered")
                     and not any(o[k] for k in ("adaptiveSCF","autoNewton","levelShift","damping"))
                     and os.getenv("AETHER_RHF_OPT") != "off")
        use_dimer = (use_metric and (method == "rhf" or opt_radical) and not mol.charge
                     and spec["basis"] in ("sto-3g","6-31g") and o["guess"] == "minao"
                     and not (o["customBases"] or o["basisMap"] or o["adaptiveSCF"]
                              or o["autoNewton"] or o["levelShift"] or o["damping"]
                              or spec.get("recovered")))
        plain_pair = (use_metric and mol.natm == 2 and use_seed and method in ("rhf","uhf")
                    and __version__ == "2.15.1" and spec["basis"] == "6-31g"
                    and not mol.charge and not (spec.get("autoRetry") or spec.get("recovered"))
                    and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                               "autoRI","customBases","basisMap"))
                    and os.getenv("AETHER_OPT_METRIC") != "identity"
                    and (not spin or os.getenv("AETHER_UHF_OPT") != "off"))
        diatomic = plain_pair and (tuple(sorted(mol.atom_charges())), spin) in _BOND_BRANCHES
        # Measured triplet branch only. An axial doublet can select a
        # different orientation of a degenerate pi space on the first solve.
        if (diatomic and spin == 2 and task == "opt" and not strict_tol and sys.platform == "win32"
                and spec["cores"] == 1 and nao <= 20 and o["guess"] == "minao"
                and not (mol.cart or mol.symmetry or mol._pseudo or mol.omega)
                and 8*nao**4 < .025*mol.max_memory*1.e6
                and "guess" not in (spec.get("pyscf") or {}) and o["stability"] == "none"
                and 1.e-7 <= o["optGradientTol"] <= 1.e-6 and o["convTol"] <= 1.e-11
                and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                and os.getenv("AETHER_BOND_SCF") != "off" and _bond_range(mol)):
            import scipy
            if np.lib.NumpyVersion(scipy.__version__) >= "1.12.0":
                dense_uhf = True
                execution["bondSCF"] = dict(predictions=0, resets=0)
        if task == "optfreq":
            use_dimer = bool((rhf_modes or oh_modes) and use_dimer)
            use_metric = diatomic or bent_spectrum or radical_modes or use_dimer or (ks_spectrum and use_metric)
            if diatomic:
                spectrum = dict(predictions=0, resets=0, denseCalls=0, refined=False, orbitalTarget=1.e-8)
                execution["pairSpectrum"] = spectrum
        # NO can converge to an orbital saddle with a plausible spin.
        # Preserve explicit guesses and dissociation scans. Here each solve
        # checks pi occupations and internal stability, and records spin.
        no_pi = no_pi or (plain_pair and method=="uhf" and spin==1 and sorted(mol.atom_charges())==[7,8]
                 and "guess" not in (spec.get("pyscf") or {}) and not strict_tol
                 and 1.0 <= np.linalg.norm(np.diff(mol.atom_coords(unit="Angstrom"),axis=0)) <= 1.45)
        # Disconnected charts, rank loss
        # and stalled trial searches fall back to Cartesian BFGS.
        # UHF internal steps require stability checks at every geometry.
        # A direct two-bond/one-angle map avoids rebuilding a redundant
        # coordinate system for a small bent first-row hydride.
        try_bent = (wide_uhf and dense_uhf and sites is None and mol.natm == 3 and nao == 20
                    and basis == "6-31g" and spin in (1,2) and not spec.get("recovered")
                    and o["convTol"] <= 1.e-10 and o["stability"] == "none"
                    and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping"))
                    and os.getenv("AETHER_OPT_METRIC") != "identity"
                    and os.getenv("AETHER_INTERNAL_OPT") != "off"
                    and os.getenv("AETHER_BENT_UHF") != "off")
        if try_bent or oh_modes:
            # Include accepted Cartesian steps even if a bent chart is
            # unavailable or is later abandoned. A clean endpoint alone
            # cannot certify the electronic path.
            execution["uhfBranch"] = dict(checked=0, maxSpinExcess=0.)
            if bent_spectrum:
                execution["uhfBranch"]["analyticSpectrum"] = True
        wide_chart = (wide_uhf and dense_uhf and sites is None and basis == "6-31g"
                      and 4 <= mol.natm <= 5 and 22 <= nao <= 24)
        internal = (task == "opt" and use_seed and not mol.charge and (5 <= mol.natm <= 24 or wide_chart)
                    and ((method in ("rhf","pbe0") and not spin)
                         or wide_chart or hydride_chart
                         or (opt_radical and dense_uhf and sys.platform == "win32" and spec["cores"] == 1))
                    and set(mol.atom_charges()) <= {1,6,7,8,9}
                    and o["device"] == "cpu" and "guess" not in (spec.get("pyscf") or {})
                    and not (o["customBases"] or o["basisMap"] or o["adaptiveSCF"]
                             or o["autoNewton"] or o["levelShift"] or o["damping"]
                             or o["autoRI"] or spec.get("recovered") or (assets and assets.pending))
                    and os.getenv("AETHER_OPT_METRIC") != "identity"
                    and os.getenv("AETHER_INTERNAL_OPT") != "off")
        internal = internal or radical_modes
        torsion_ks = (task == "opt" and small_ks and use_metric and not strict_tol
                      and o["grid"] in (2,3) and o["optGradientTol"] >= 1.e-5
                      and o["convTol"] <= 1.e-9 and o["maxCycle"] >= 40
                      and o["diisSpace"] == 8 and o["stability"] == "none"
                      and os.getenv("AETHER_INTERNAL_OPT") != "off"
                      and os.getenv("AETHER_OPT_METRIC") != "identity" and _torsion_chain(mol))
        stationary_ks = (torsion_ks and method in ("pbe","b3lyp") and o["convTol"] <= 1.e-11
                         and not (assets and assets.pending)
                         and os.getenv("AETHER_RKS_STATIONARY") != "off")
        # Interpolate the full MP2 energy and force on an isolated bond.
        # For peroxide, include the soft torsion in internal coordinates.
        # Retain the original SCF tolerances, active space and Cartesian
        # force test. Reject degenerate references before using the chart.
        mp2_chart = (task == "opt" and method == "mp2" and not spin and use_metric
                     and use_seed and not mol.charge and sys.platform == "win32"
                     and spec["cores"] == 1 and __version__ == "2.15.1" and basis in ("sto-3g","6-31g")
                     and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                     and 3.e-7 <= o["optGradientTol"] <= 3.e-5
                     and "guess" not in (spec.get("pyscf") or {}) and not spec.get("autoRetry")
                     and not spec.get("recovered") and o["stability"] == "none"
                     and not any(o[k] for k in ("autoNewton","adaptiveSCF","levelShift","damping",
                                                "autoRI","customBases","basisMap"))
                     and os.getenv("AETHER_OPT_METRIC") != "identity"
                     and os.getenv("AETHER_INTERNAL_OPT") != "off"
                     and os.getenv("AETHER_MP2_CHART") != "off"
                     and ((mol.natm == 2 and basis == "6-31g" and
                           tuple(sorted(mol.atom_charges())) in ((1,3),(1,9),(6,8),(7,7)))
                          or (sorted(mol.atom_charges()) == [1,1,8,8] and _torsion_chain(mol))))
        # A connected hydride has soft angles and torsions that a Cartesian
        # identity metric treats like stretches. Keep explicit guesses, restart
        # paths, finite differences and weakly bound fragments unchanged.
        rhf_chart = (method == "rhf" and not spin and use_seed and not mol.charge
                     and (task == "optfreq" or _torsion_chain(mol)) and 4 <= mol.natm <= 6
                     and __version__ == "2.15.1" and sys.platform == "win32" and spec["cores"] == 1
                     and basis in ("sto-3g","6-31g") and nao <= 26 and o["device"] == "cpu"
                     and not (mol.symmetry or mol.cart or mol._pseudo or mol.omega or strict_tol
                              or o["numericalHessian"] or o["autoRI"] or o["customBases"] or o["basisMap"]
                              or o["adaptiveSCF"] or o["autoNewton"] or o["damping"] or o["levelShift"]
                              or spec.get("recovered") or spec.get("autoRetry") or (assets and assets.pending)
                              or "guess" in (spec.get("pyscf") or {}))
                     and o["stability"] == "none" and o["maxCycle"] >= 40 and o["diisSpace"] == 8
                     and o["convTol"] <= 1.e-11 and 1.e-7 <= o["optGradientTol"] <= 1.e-6
                     and os.getenv("AETHER_OPT_METRIC") != "identity"
                     and os.getenv("AETHER_INTERNAL_OPT") != "off"
                     and os.getenv("AETHER_RHF_CHART") != "off"
                     and (task == "opt" or os.getenv("AETHER_OPT_SPECTRUM") != "off")
                     and _connected_hydride(mol))
        if ump2_opt or corr_formyl:
            use_metric = True
            mp2_chart = mol.natm == 2
        if mp2_chart and mol.natm == 2:
            diatomic = True
        if fitted:
            # One optimizer and one trust history. Do not recheck a fitted
            # gradient using a different, conventional stationary operator.
            internal = (mol.natm >= 3 and os.getenv("AETHER_OPT_METRIC") != "identity"
                        and os.getenv("AETHER_INTERNAL_OPT") != "off")
            diatomic = no_pi = try_bent = use_dimer = rotor_pair = torsion_ks = rhf_chart = False
            rotate = False
        mf, frames, gradmax, opt_solver = optimize(mol, solve, o["optSteps"], assets,
            correlated if method in POST else None, execution, mp2_chart=mp2_chart, bond_metric=use_metric,
            rhf_chart=rhf_chart, dimer_spectrum=bool(task == "optfreq" and use_dimer),
            dimer_metric=use_dimer, rotor_pair=rotor_pair,
            path_memory=memory if o["aetherSCF"]=="auto" and task=="opt" else None,
            path_dimer=method=="rhf" and basis in ("sto-3g","6-31g"),
            path_metric=doublet_path or (task=="opt" and method=="rhf" and not spin and not mol.charge
                         and o["solvent"]=="none" and o["device"]=="cpu"
                         and o["aetherSCF"]=="auto" and o["guess"]=="minao" and not assets
                         and not (mol.cart or mol.symmetry or mol._pseudo or ecp or strict_tol
                                  or o["customBases"] or o["basisMap"] or o["ri"] or o["autoRI"]
                                  or o["x2c"] or o["spinSeed"] or spec.get("recovered")
                                  or spec.get("autoRetry") or "guess" in (spec.get("pyscf") or {}))
                         and os.getenv("AETHER_PATH_METRIC") != "off"),
            diatomic=diatomic, no_pi=no_pi, gradient_tol=o["optGradientTol"],
            spectrum=spectrum, internal=internal, try_bent=try_bent or corr_formyl, torsion_ks=torsion_ks,
            rotation_task=task if rotate and use_metric else None,
            refine_uhf=(opt_radical and not oh_modes and dense_uhf and sys.platform == "win32" and spec["cores"] == 1
                        and "guess" not in (spec.get("pyscf") or {})
                        and np.count_nonzero(mol.atom_charges()==8) == 2
                        and os.getenv("AETHER_OH_WATER_OPT") != "cartesian"
                        and os.getenv("AETHER_UHF_ENDPOINT") != "off"))
        if corr_formyl:
            branch = execution["formylBranch"]
            require(not branch.get("reviewOverlap") and _hessian_branch(mf),
                    "branch-change: UMP2 formyl endpoint needs electronic review")
            if branch["maxSpinExcess"] > .1:
                branch["reviewSpin"] = True
        if execution.get("uhfBranch", {}).get("reseeds"):
            require(not execution["uhfBranch"].get("reviewOverlap")
                    and _hessian_branch(mf),
                    "branch-change: recovered UHF endpoint requires electronic review")
        if rhf_chart and execution.get("optimization", {}).get("coordinates") == "redundant-internal":
            require(_hessian_branch(mf), "branch-change: check the final closed-shell determinant")
        if (rhf_modes and execution.get("optimization", {}).get("coordinates") == "flexible-dimer"):
            require(_hessian_branch(mf), "branch-change: verify the closed-shell dimer before calculating modes")
        if oh_modes:
            branch = execution["uhfBranch"]
            internal = execution.get("internalUHF", {})
            residual = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ,
                                                       mf.get_fock(h1e=_uhf_one_body(mf)[0], dm=mf.make_rdm1()))))
            branch.update(waterDonor=not oh_donor, spectrumResidual=residual,
                          spectrumStationary=residual <= 1.e-9 and _positive_uhf_trial(mf, {}))
            require(branch["spectrumStationary"] and not branch.get("reviewOverlap")
                    and not branch.get("reviewSpin") and internal.get("minCurvature",0.) > 1.e-5,
                    "branch-change: OH-water modes require a stable continuous doublet")
        if bent_spectrum or radical_modes:
            # Even a fallback to a Cartesian search needs a stationary,
            # isolated reference before producing vibrational shifts.
            branch = execution["uhfBranch"]
            residual = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ,
                                                        mf.get_fock(h1e=_uhf_one_body(mf)[0], dm=mf.make_rdm1()))))
            branch["spectrumResidual"] = residual
            branch["spectrumStationary"] = residual <= 1.e-9 and _positive_uhf_trial(mf, {})
            if radical_modes:
                branch["analyticSpectrum"] = True
                require(branch["spectrumStationary"] and not branch.get("reviewOverlap")
                        and not branch.get("reviewSpin"),
                        "branch-change: hydride modes require a continuous stable UHF reference")
            else:
                # Preserve the diagnostics for a rejected bent chart.
                require(branch["spectrumStationary"] or branch.get("reviewSpin"),
                        "branch-change: UHF frequencies require a stable stationary reference")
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
        elif method in ("mp2","scs-mp2","sos-mp2") and getattr_static(mf, "_aether_fit", None) is not None and not (assets and assets.extended):
            _, os_part, ss_part = fitted.mp2(mf, o["frozen"])
            ss,oscale=(1.,1.) if method=="mp2" else (0.,1.3) if method=="sos-mp2" else (o["sameSpin"],o["oppositeSpin"])
            energy = ref+ss*ss_part+oscale*os_part
            if method!="mp2":
                extra["diagnostics"]={"sameSpinHa":ss_part,"oppositeSpinHa":os_part,"sameSpinScale":ss,"oppositeSpinScale":oscale}
            corr = None
        elif method in ("mp2","b2plyp","scs-mp2","sos-mp2"):
            corr = opt_solver or _conventional_mp2(mf, o["frozen"])
            if opt_solver is None:
                corr.kernel(eris=_ump2_eris(corr), with_t2=bool(o["analyticGradient"] or assets and assets.extended))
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
        extra["excitations"] = excited(mf, method, task, o["roots"], assets, fitted, getattr_static(mf, "_aether_fit", None))
    if task in ("freq", "optfreq"):
        if stencil_doublet:
            require(not execution.get("uhfBranch", {}).get("reviewOverlap"),
                    "branch-change: strict Hessian minimum needs electronic review")
            reference_space = (mf.mol, ae["occupied"](mf.mo_coeff, mf.mo_occ))
        inversion = execution.get("uhfBranch", {}).get("threeCoordinate", False)
        vibration_options = {"inversion": True} if inversion else {}
        extra.update(vibration(mf, o, solve, assets, **vibration_options))
        # Force convergence alone cannot establish a minimum. Preserve
        # signed modes and surface the same review flag as Study to direct
        # clients, without declaring an exact saddle order from soft modes.
        if task == "optfreq" and any(f < 0 for f in extra["frequencies"]):
            extra["modeReview"] = dict(reason="imaginary-mode-review",
                                       imaginaryCount=sum(f < 0 for f in extra["frequencies"]),
                                       lowestCm1=min(extra["frequencies"]))
        if "massSeries" in extra:
            # Do not assign shifts by sorted mode number. The sum is invariant
            # to crossings. Withhold ZPE shifts away from candidate minima.
            f0 = extra["frequencies"]
            for row in extra["massSeries"]["variants"]:
                f = row["frequencies"]
                row["deltaZpeCm"] = (.5*(math.fsum(f)-math.fsum(f0))
                    if task=="optfreq" and min(f0)>0 and min(f)>0 else None)
    if o["analyticGradient"]:
        if getattr_static(mf, "_aether_fit", None) is not None:
            gradient = solve.gradient(mf)
        else:
            derivative = gradient_driver(corr if method in POST else mf)
            if hasattr(derivative,"grid_response"):
                derivative.grid_response = True
            if o["ri"] and hasattr(derivative,"auxbasis_response"):
                derivative.auxbasis_response = True
            gradient = np.asarray(_checked_gradient(derivative, execution))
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
    if getattr_static(mf, "_aether_fit", None) is not None:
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
    shared = type(mf) in (scf.hf.RHF, scf.uhf.UHF)
    dip_args, pop_args, spin_args = {}, {}, {}
    if shared or unrestricted:
        dm = mf.make_rdm1()
    if (dense_rhf and execution.get("denseRHFCalls") and type(mf) is scf.hf.RHF
            and mf._eri is not None and mf._eri.ndim == 4 and not mf.mol.symmetry
            and np.isrealobj(mf.mo_coeff) and np.all(np.isin(mf.mo_occ, (0,2)))
            and np.any(mf.mo_occ == 0) and np.any(mf.mo_occ == 2)):
        # Flag a spin-lowering direction without changing the requested RHF solution.
        eigenvalue = float(np.linalg.eigvalsh(_rhf_spin_mode(mf, dm))[0])
        execution["rhfToUhf"] = dict(minCurvature=eigenvalue, review=eigenvalue <= 1.e-5,
                                     unstable=eigenvalue < -1.e-5)
    if unrestricted:
        overlap = _uhf_one_body(mf)[1] if dense_uhf else None
        if overlap is None:
            overlap = mf.get_ovlp()
        if no_pi:
            # A rejected line-search trial need not be the returned state.
            execution["noPiBranch"]["spinExcess"] = float(mf.spin_square()[0]-.75)
        if (type(mf) is scf.uhf.UHF and (method=="uhf" or no_pi or corr_formyl) and 0 < mf.mol.spin
                and mf.mol.nao<=32 and not mf.mol.symmetry and not np.iscomplexobj(mf.mo_coeff)
                and all(np.all(np.isin(occ,(0,1))) for occ in mf.mo_occ)
                and tuple(mf.mo_occ.sum(axis=1))==mf.mol.nelec):
            pairs = _spin_pairs(mf,overlap)
            weights = _spin_weights(mf.mol.spin, pairs["pairDeficits"], mf.mol.nao)
            if weights is not None:
                pairs["weightsByMultiplicity"] = weights
            execution["spinPairs"] = pairs
        spinpop = np.diag((dm[0]-dm[1]) @ overlap)
        extra["spinPopulations"] = [float(sum(spinpop[i:j])) for _,_,i,j in mf.mol.aoslice_by_atom()]
    if shared:
        dip_args['dm'] = pop_args['dm'] = dm
        if unrestricted:
            spin_args['s'] = pop_args['s'] = overlap
    settings = dict(pyscfVersion=__version__, basis=basis, xc=o["functional"] or DFT.get(method),
                    reference="GHF" if ghf else "ROHF" if rohf else ("U" if unrestricted else "R") + ("KS" if method in DFT else "HF"),
                    integrals="DF-J/SGX-K" if o["sgx"] else "DF" if o["ri"] else "fitted" if getattr_static(mf, "_aether_fit", None) is not None else "conventional",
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
    return dict(method=" ﾂｷ ".join(variants), task=task, atoms=geometry(mf.mol),
                electronicSettings=settings, ecp=o["ecp"], ecpElectrons=sum(removed),
                electrons=int(mol.nelectron), sgx=o["sgx"], x2c=o["x2c"],
                energyUnit="Ha", energy=energy, energies=history[-1000:], converged=True,
                scfEnergy=ref, correlationEnergy=energy-ref, orbitals=levels, frozen=o["frozen"],
                spinSquare=float(mf.spin_square(**spin_args)[0]) if unrestricted or ghf else spin*(spin+2)/4,
                dipole=[float(c) for c in mf.dip_moment(verbose=0, **dip_args)], dipoleUnit="D",
                charges=[float(q) for q in mf.mulliken_pop(verbose=0, **pop_args)[1]], **extra)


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
