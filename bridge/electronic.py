"""Local Aether electronic-state search, active spaces and basis catalogs."""
import argparse
import functools
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
import time

if __name__ == "__main__":
    os.environ["PYSCF_CONFIG_FILE"] = os.devnull
    for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[_key] = "1"

import numpy as np
import pyscf
from pyscf import dft, gto, lib, scf
from pyscf.dft import libxc
from pyscf.gto.basis import bse


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integer(value, low, high):
    return type(value) is int and low <= value <= high


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def problem(exc):
    return f"{type(exc).__name__}: {str(exc)[:240]}"


def functionals(query=""):
    """Density-functional derivatives as advertised by the installed LibXC."""
    rows=[]
    for name, idx in libxc.available_libxc_functionals().items():
        if query.upper() not in name.upper():
            continue
        idx=int(idx)
        row=dict(id=idx, name=name)
        try:
            order=int(libxc.max_deriv_order(idx))
            row.update(family=libxc.xc_type(idx), maxDensityDerivative=order,
                       energy=order>=0, first=order>=1, second=order>=2,
                       needsLaplacian=bool(libxc.needs_laplacian(idx)))
        except Exception as exc:
            row["error"]=problem(exc)
        rows.append(row)
    return dict(libxc=libxc.libxc_version(), pyscf=pyscf.__version__, entries=rows,
                scope="LibXC density derivatives, nuclear gradients and Hessians require separate checks.")


def bases(query=""):
    def select(names):
        return sorted(n for n in names if query.lower() in n.lower())
    package=bse.basis_set_exchange
    return dict(pyscf=pyscf.__version__, aliases=select(gto.basis.ALIAS),
                basisSetExchange=getattr(package, "__version__", None),
                bse=select(package.get_all_basis_names()) if package else [])


def check_shells(shells):
    require(isinstance(shells, list) and 1<=len(shells)<=128, "Expected PySCF numeric shells")
    for shell in shells:
        require(isinstance(shell,list) and 2<=len(shell)<=129 and integer(shell[0],0,7),
                "Use [angularMomentum, [exponent, coefficient, ...], ...]")
        for p in shell[1:]:
            require(isinstance(p,list) and 2<=len(p)<=33 and len(p)==len(shell[1]) and
                    all(finite(x) and abs(x)<1e14 for x in p) and p[0]>1e-12, "Invalid Gaussian primitive")
        require(all(any(line[k] != 0 for line in shell[1:]) for k in range(1,len(shell[1]))),
                "Zero contraction")
    return shells


@functools.lru_cache(maxsize=128)
def _named(name, element):
    require(re.fullmatch(r"[a-zA-Z0-9+*(),_.-]{1,80}", name) and ".." not in name and
            not Path(name).exists(), "Provide a local basis name, not a path")
    return gto.basis.load(name,element)


def basis_data(spec, element):
    require(element in gto.mole.ELEMENTS[1:37], "This all-electron tool supports H through Kr")
    refs=[]
    uncontract=False
    if isinstance(spec,dict):
        require(set(spec)<={"name","uncontract"} and type(spec.get("uncontract",False)) is bool,
                "Invalid basis modifier")
        uncontract=spec.get("uncontract",False)
        spec=spec.get("name")
    if isinstance(spec,list):
        shells=check_shells(spec)
    elif isinstance(spec,str) and spec.startswith("bse:"):
        db=bse.basis_set_exchange
        require(db is not None,"Optional basis_set_exchange is absent in this environment")
        name=spec[4:]
        require(name in db.get_all_basis_names(), "Select an exact local BSE basis name")
        data=db.get_basis(name,elements=[element])
        require(not any("ecp_potentials" in e for e in data["elements"].values()),
                "ECP basis requires a matching potential in a separate ECP job")
        shellmap,refs=bse._orbital_basis(data)
        shells=shellmap[element]
    else:
        require(isinstance(spec,str), "Invalid basis name")
        shells=_named(spec,element)
    if uncontract:
        shells=gto.uncontracted_basis(shells)
    return dict(element=element, shells=shells, sha256=fingerprint(shells), referenceKeys=refs)


def read(filename):
    """Read one XYZ frame in Å or an Aether molecular JSON object."""
    f=Path(filename)
    require(f.is_file() and f.stat().st_size<=2**20,"Use a local XYZ/JSON file up to 1 MiB")
    text=f.read_text(encoding="utf-8-sig")
    if text.lstrip().startswith("{"):
        obj=json.loads(text)
        require(isinstance(obj,dict) and set(obj)<={"atoms","charge","basis","elementBasis","atomBasis"},
                "Use atoms, charge, basis, elementBasis and atomBasis")
        return Molecule(**obj)
    lines=text.strip().splitlines()
    require(len(lines)>=3 and int(lines[0])==len(lines)-2,"Expected one XYZ frame")
    atoms=[]
    for row in lines[2:]:
        el,x,y,z=row.split()
        atoms.append(dict(el=el,x=float(x),y=float(y),z=float(z)))
    return Molecule(atoms)


def _labels(labels):
    require(isinstance(labels,(list,tuple)) and 1<=len(labels)<=24,"Specify AO labels such as 'N 2p'")
    patterns=[]
    for label in labels:
        match=re.fullmatch(r"([A-Z][a-z]?)([0-9]{0,2}) ([1-9][0-9]?[spdfgh][xyz0-9+-]{0,4})",label)
        require(match is not None,"Use labels such as 'N 2p', 'Fe 3d' or 'C2 2pz'")
        el,site,orbital=match.groups()
        patterns.append(r"\b"+el+(site or r"[0-9]*")+r"\s+"+re.escape(orbital))
    return patterns


class Molecule:
    def __init__(self, atoms, charge=0, basis="sto-3g", elementBasis=None, atomBasis=None):
        require(isinstance(atoms,list) and 1<=len(atoms)<=64 and integer(charge,-20,20),"Invalid atom count/charge")
        for i,a in enumerate(atoms):
            require(isinstance(a,dict) and set(a)=={"el","x","y","z"} and a["el"] in gto.mole.ELEMENTS[1:37]
                    and all(finite(a[k]) and abs(a[k])<10000 for k in "xyz"), "Invalid atom, H through Kr only")
            require(all(sum((a[k]-b[k])**2 for k in "xyz")>=.0025 for b in atoms[:i]), "Overlapping atoms")
        elementBasis={} if elementBasis is None else elementBasis
        atomBasis={} if atomBasis is None else atomBasis
        require(isinstance(elementBasis,dict) and elementBasis.keys()<={a["el"] for a in atoms} and
                isinstance(atomBasis,dict) and atomBasis.keys()<={str(i+1) for i in range(len(atoms))},
                "Check elementBasis and one-based atomBasis keys")
        self.input=dict(atoms=atoms,charge=charge,basis=basis,elementBasis=elementBasis,atomBasis=atomBasis)
        self.ne=sum(gto.charge(a["el"]) for a in atoms)-charge
        self.xyz=[]
        self.basis={}
        self.metadata={}
        for i,a in enumerate(atoms,1):
            el=a["el"]
            label=el+str(i)
            self.xyz.append((label,tuple(a[k] for k in "xyz")))
            spec=atomBasis.get(str(i),elementBasis.get(el,basis))
            self.metadata[label]=data=basis_data(spec,el)
            self.basis[label]=data["shells"]
        cost=sum((2*s[0]+1)*(len(s[1])-1) for shells in self.basis.values() for s in shells)
        require(cost<=200,"Limit electronic-state exploration to 200 AOs")

    def build(self, multiplicity):
        spin=multiplicity-1
        require(integer(multiplicity,1,15) and self.ne>0 and spin<=self.ne and (self.ne-spin)%2==0,
                "Electron count and multiplicity disagree")
        mol=gto.M(atom=self.xyz, basis=self.basis, charge=self.input["charge"], spin=spin,
                  unit="Angstrom", max_memory=1024, verbose=0)
        require(mol.nelec[0]<=mol.nao_nr(), "Too few basis functions")
        return mol

    def predictive_scan(self, frames, method="PBE", grid=1, mode="ridge", audit=False, opencl=False):
        """Closed-shell geometry sequence in Å. Reset history at each new scan."""
        import runpy
        scan = runpy.run_path(str(Path(__file__).with_name("predictive_scf.py")))["scan"]
        return scan(self, frames, method, grid, mode, audit, opencl)

    def search_electronic_states(self, multiplicities=None, initial_guesses="multiple", stability=True,
                                 xc=None, max_cycles=80):
        spins=multiplicities if multiplicities is not None else [1+self.ne%2]
        guesses=["minao","atom","1e","broken"] if initial_guesses=="multiple" else (
            [initial_guesses] if isinstance(initial_guesses,str) else initial_guesses)
        require(1<=len(spins)<=6 and 1<=len(guesses)<=4 and all(g in ("minao","atom","1e","broken") for g in guesses)
                and integer(max_cycles,1,200),"Invalid guesses or search limits")
        if xc is not None:
            require(isinstance(xc,str) and re.fullmatch(r"[A-Za-z0-9_,.*+ -]{1,100}",xc) and
                    not re.search(r"(^|[^a-zA-Z0-9])\d+\s*(,|$)",xc), "Use a LibXC name or weighted expression")
            libxc.parse_xc(xc)
        states=States(self,dict(multiplicities=spins,initial_guesses=guesses,stability=stability,
                                xc=xc,max_cycles=max_cycles))
        # This cache expires with the search. Direct-SCF calculations never
        # allocate a tensor just to populate it.
        integrals={}
        grid_kernel=None
        grid_tiles={}
        if xc:
            import runpy
            grid_kernel=runpy.run_path(str(Path(__file__).with_name("aether_scf.py")))["grid_kernel"]
        for m in dict.fromkeys(spins):
            mol=self.build(m)
            for guess in dict.fromkeys(guesses):
                if guess=="broken" and (mol.spin or mol.nelec[0]>=mol.nao_nr()):
                    continue
                states.solve(mol,guess,_integrals=integrals,_kernel=grid_kernel,_tiles=grid_tiles)
        return states


def _sqrt_overlap(S):
    eig,U=np.linalg.eigh(S)
    require(eig.min()>1e-10,"Near-linear dependence, review basis before interpreting projections")
    return (U*np.sqrt(eig))@U.T


class States:
    def __init__(self,system,options):
        self.system=system
        self.options=options
        self.rows=[]
        self.scfs={}

    def solve(self,mol,guess,*,_integrals=None,_kernel=None,_tiles=None):
        row=dict(index=len(self.rows),multiplicity=mol.spin+1,initialGuess=guess,converged=False)
        self.rows.append(row)
        start=time.perf_counter()
        try:
            u=bool(mol.spin or guess=="broken")
            xc=self.options["xc"]
            mf=((dft.UKS if u else dft.RKS) if xc else (scf.UHF if u else scf.RHF))(mol)
            if xc:
                mf.xc=xc
                mf.grids.level=3
            row["method"]=type(mf).__name__
            mf.chkfile=None
            mf.max_cycle=self.options["max_cycles"]
            mf.conv_tol=1e-9
            if _integrals is not None:
                # Spatial Coulomb integrals depend on the complete libcint
                # environment, not multiplicity or starting density. Keep
                # the backend's choice of direct SCF when no ERIs exist.
                key=(mol.cart,mol._atm.tobytes(),mol._bas.tobytes(),mol._env.tobytes())
                if key in _integrals:
                    mf._eri=_integrals[key]
                    # The returned solvers may coexist during active-space
                    # analysis. Do not let one solver edit another's tensor.
                    mf._eri.flags.writeable=False
            S=mf.get_ovlp()
            X=_sqrt_overlap(S)
            row["overlapMinEigenvalue"]=float(np.linalg.eigvalsh(S)[0])
            initial={}
            if guess=="broken":
                from scipy.linalg import eigh
                coeff=eigh(mf.get_hcore(),S)[1]
                n=mol.nelec[0]
                occupied=[]
                for sign in (1,-1):
                    c=coeff[:,:n].copy()
                    c[:,-1]=(coeff[:,n-1]+sign*coeff[:,n])/math.sqrt(2)
                    occupied.append(c@c.T)
                initial["dm0"]=np.array(occupied)
            else:
                mf.init_guess=guess
            energy=mf.kernel(**initial) if _kernel is None else _kernel(mf,shared=_tiles,**initial)
            row["cycles"]=int(getattr(mf,"cycles",0))
            require(mf.converged and np.isfinite(energy),"SCF did not converge")
            dm=np.asarray(mf.make_rdm1())
            total=dm.sum(axis=0) if u else dm
            s2=float(mf.spin_square()[0]) if u else 0.
            natural=np.linalg.eigvalsh(X@total@X)[::-1]
            row.update(converged=True,energyHa=float(energy),spinSquare=s2,
                       spinExcess=s2-mol.spin*(mol.spin+2)/4,
                       occupations=np.asarray(mf.mo_occ).tolist(), orbitalEnergiesHa=np.asarray(mf.mo_energy).tolist(),
                       spinSummedSCFOccupations=natural.tolist(),
                       mullikenCharge=np.asarray(mf.mulliken_pop(verbose=0)[1]).tolist())
            if u:
                row["mullikenSpin"]=np.asarray(mf.mulliken_spin_pop(verbose=0)[1]).tolist()
            for i,other in self.scfs.items():
                if other.mol.spin!=mol.spin:
                    continue
                prev=other.make_rdm1()
                diff=total-(prev.sum(0) if prev.ndim==3 else prev)
                if abs(other.e_tot-energy)<1e-7 and np.linalg.norm(X@diff@X)<1e-5:
                    row["sameTotalDensityAndEnergyAs"]=i
                    break
            self.scfs[row["index"]]=mf
            if _integrals is not None and key not in _integrals and mf._eri is not None:
                pairs=mol.nao*(mol.nao+1)//2
                if mf._eri.dtype==np.float64 and mf._eri.shape==(pairs*(pairs+1)//2,):
                    _integrals[key]=mf._eri
            if self.options["stability"]:
                try:
                    _,_,inside,outside=mf.stability(internal=True,external=True,return_status=True)
                    row.update(internallyStable=bool(inside) if inside is not None else None,
                               externallyStable=bool(outside) if outside is not None else None)
                except Exception as exc:
                    row["stabilityError"]=problem(exc)
        except Exception as exc:
            row.update(converged=False,error=problem(exc))
        row["seconds"]=time.perf_counter()-start

    def diagnose(self):
        return dict(states=self.rows,scfSuccesses=len(self.scfs),
                    note="SCF spin-summed occupations only. Check spin and stability before selecting a state.")

    def _state(self,state):
        if state is None and self.scfs:
            state=next(iter(self.scfs))
        require(state in self.scfs, "Choose a converged zero-based state index")
        return state,self.scfs[state]

    def suggest_active_spaces(self,labels,methods=("AVAS","DMET-CAS"),thresholds=(.2,),state=None):
        from pyscf.mcscf import avas, dmet_cas
        index,mf=self._state(state)
        labels=list(labels)
        patterns=_labels(labels)
        require(len(thresholds)>0 and all(finite(t) and 0<t<1 for t in thresholds),"Check AVAS thresholds")
        require(1<=len(methods)<=2 and set(methods)<={"AVAS","DMET-CAS"},"Choose AVAS or DMET-CAS")
        spaces=ActiveSpaces(index,mf,labels)
        for method in methods:
            for threshold in thresholds if method=="AVAS" else [.05]:
                row=dict(method=method,threshold=threshold,index=len(spaces.rows))
                spaces.rows.append(row)
                try:
                    if method=="AVAS":
                        ref=mf.mol.copy()
                        ref.basis="minao"
                        ref.build(False,False)
                        require(all(len(ref.search_ao_label(p)) for p in patterns),"A target is missing from MINAO")
                        solver=avas.AVAS(mf,patterns,threshold=threshold,openshell_option=3)
                        n,e,mo=solver.kernel()
                        row["reference"]="MINAO, all singly occupied orbitals retained"
                        if mf.mo_coeff.ndim==3:
                            row["warning"]="PySCF AVAS uses alpha orbitals for unrestricted references"
                    else:
                        require(mf.mo_coeff.ndim==2,"DMET-CAS here uses restricted references")
                        require(all(len(mf.mol.search_ao_label(p)) for p in patterns),"A requested AO is missing")
                        n,e,mo=dmet_cas.kernel(mf,mf.make_rdm1(),patterns,threshold=threshold)
                    spaces.add(row,int(n),int(e),mo,patterns)
                except Exception as exc:
                    row["error"]=problem(exc)
        return spaces

    def transition_orbitals(self,roots=1,state=None):
        from pyscf import tdscf
        index,mf=self._state(state)
        require(mf.mo_coeff.ndim==2 and integer(roots,1,10),"TDA needs a restricted reference and 1–10 roots")
        td=tdscf.TDA(mf)
        td.nstates=roots
        td.conv_tol=1e-7
        energies,_=td.kernel()
        require(len(energies)==roots and all(td.converged),"TDA root unavailable")
        strengths=td.oscillator_strength()
        rows=[]
        for i,E in enumerate(energies):
            weights,coeff=td.get_nto(state=i+1,verbose=0)
            rows.append(dict(root=i+1,excitationHa=float(E),oscillatorStrength=float(strengths[i]),
                             weights=weights.tolist(),hole=coeff[:,0].tolist(),
                             particle=coeff[:,mf.mol.nelec[0]].tolist()))
        return dict(state=index,method="singlet TDA",aoLabels=mf.mol.ao_labels(),roots=rows)

    def report(self):
        source=dict(molecule=self.system.input,search=self.options)
        return dict(format="aether.electronic.v1",input=source,inputSHA256=fingerprint(source),
                    pyscf=pyscf.__version__,libxc=libxc.libxc_version(),basisData=self.system.metadata,
                    **self.diagnose())


class ActiveSpaces:
    def __init__(self,state,mf,labels):
        self.state,self.mf,self.labels=state,mf,labels
        self.rows=[]
        self.orbitals={}

    def add(self,row,n,e,mo,patterns):
        mol=self.mf.mol
        a=(e+mol.spin)//2
        b=e-a
        require(0<=b<=a<=n and a-b==mol.spin and n>0,"Empty or spin-incompatible projected space")
        dim=math.comb(n,a)*math.comb(n,b)
        core=(mol.nelectron-e)//2
        c=mo[:,core:core+n]
        projected=_sqrt_overlap(self.mf.get_ovlp())@c
        contributions={}
        for label,pattern in zip(self.labels,patterns):
            indices=mol.search_ao_label(pattern)
            contributions[label]=(projected[indices,:]**2).sum(0).tolist()
        row.update(orbitals=n,electrons=e,alpha=a,beta=b,core=core,determinants=dim,
                   ciVectorMiB=dim*8/2**20,activeCoefficients=c.tolist(),lowdinWeights=contributions)
        if dim<=1:
            row["warning"]="No determinant flexibility in this spin sector"
        else:
            self.orbitals[row["index"]]=mo

    def calculate(self,method="CASCI",roots=None,*,weights=None,memory_mb=None):
        import runpy
        api=runpy.run_path(str(Path(__file__).with_name('cas_resources.py')))
        w=api["weights"](weights) if weights is not None else []
        if roots is None:
            roots=len(w) or 1
        require(method in ("CASCI","CASSCF","SA-CASSCF") and type(roots) is int and roots>=1 and
                (method=="SA-CASSCF")== (roots>1) and (not w or len(w)==roots),
                "Specify one positive weight per root for SA-CASSCF")
        mf=self.mf.copy()
        if memory_mb is not None:
            require(type(memory_mb) is int and memory_mb>0,"Provide a positive memory budget in MB")
            mf.max_memory=memory_mb
        results=[]
        for i,mo in self.orbitals.items():
            item=self.rows[i]
            r=dict(index=i,method=method,roots=roots,converged=False)
            results.append(r)
            try:
                require(mf.mo_coeff.ndim==2 and not hasattr(mf,"xc"),"Use a restricted HF reference")
                mode="casci" if method=="CASCI" else "casscf"
                r["resources"]=api["estimate"](item["orbitals"],item["electrons"],mf.mol.spin,
                     mf.max_memory,roots=roots,mode=mode,nao=mf.mol.nao_nr())
                solver,row=api["solve"](mf,item["orbitals"],item["electrons"],[],mode=mode,
                     max_cycle=100,conv_tol=1.e-9,initial_mo=mo,
                     state_weights=w or ([1./roots]*roots if roots>1 else []))
                r.update(converged=True,energyHa=row["energy"],activeNaturalOccupations=row["occupations"],
                         spinSquare=row["spinSquare"])
                if roots>1:
                    r.update(stateEnergiesHa=np.asarray(solver.e_states).tolist(),stateWeights=row["stateWeights"],
                             stateRoots=row["stateRoots"])
            except Exception as exc:
                r.update(converged=False,error=problem(exc))
        return results

    def orbital_cube(self,filename,candidate=0,orbital=1,points=48):
        """Export one projected orbital, from a zero-based space and one-based orbital."""
        from pyscf.tools import cubegen
        target=Path(filename)
        require(target.suffix.lower()==".cube" and not target.exists(),"Choose a new .cube file")
        require(integer(candidate,0,len(self.rows)-1) and integer(points,20,100),"Check candidate or grid")
        row=self.rows[candidate]
        require(integer(orbital,1,row.get("orbitals",0)), "Choose a one-based active orbital")
        c=np.asarray(row["activeCoefficients"])[:,orbital-1]
        with tempfile.TemporaryDirectory(prefix="aether-orbital-") as temp:
            path=Path(temp)/"active.cube"
            cubegen.orbital(self.mf.mol,str(path),c,nx=points,ny=points,nz=points)
            data=path.read_bytes()
        with target.open("xb") as output:
            output.write(data)
        return dict(candidate=candidate,orbital=orbital,pointsPerAxis=points,
                    sha256=hashlib.sha256(data).hexdigest())

    def report(self):
        return dict(state=self.state,labels=self.labels,aoLabels=self.mf.mol.ao_labels(),candidates=self.rows,
                    memoryScope="One real CI vector only. Excludes integrals, solver subspace and workspace.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    catalog=p.add_mutually_exclusive_group()
    catalog.add_argument("--libxc",nargs="?",const="")
    catalog.add_argument("--bases",nargs="?",const="")
    catalog.add_argument("--basis-data")
    p.add_argument("--element")
    p.add_argument("input",nargs="?")
    p.add_argument("--basis")
    p.add_argument("--charge",type=int)
    p.add_argument("--multiplicities",type=int,nargs="+")
    p.add_argument("--guess",default="minao",choices=("minao","1e","atom","broken","multiple"))
    p.add_argument("--xc")
    p.add_argument("--stability",action="store_true")
    p.add_argument("--state",type=int)
    p.add_argument("--project",nargs="+")
    p.add_argument("--thresholds",nargs="+",type=float,default=[.2])
    p.add_argument("--casci",action="store_true")
    p.add_argument("--tda-roots",type=int)
    p.add_argument("--cube")
    p.add_argument("--candidate",type=int,default=0)
    p.add_argument("--orbital",type=int,default=1)
    args=p.parse_args()
    lib.num_threads(1)
    if args.libxc is not None:
        result=functionals(args.libxc)
    elif args.bases is not None:
        result=bases(args.bases)
    elif args.basis_data is not None:
        result=basis_data(args.basis_data,args.element)
    else:
        require(args.input and (not (args.casci or args.cube) or args.project),"Use XYZ/JSON and --project for CASCI or cube export")
        molecule=read(args.input)
        overrides={k:v for k,v in vars(args).items() if k in ("charge","basis") and v is not None}
        if overrides:
            molecule=Molecule(**{**molecule.input,**overrides})
        states=molecule.search_electronic_states(args.multiplicities,args.guess,args.stability,args.xc)
        result=states.report()
        if args.project:
            spaces=states.suggest_active_spaces(args.project,state=args.state,thresholds=args.thresholds)
            result["active"]=spaces.report()
            if args.casci:
                result["casci"]=spaces.calculate()
            if args.cube:
                result["cube"]=spaces.orbital_cube(args.cube,args.candidate,args.orbital)
        if args.tda_roots is not None:
            result["transitions"]=states.transition_orbitals(args.tda_roots,args.state)
    print(json.dumps(result,indent=2,allow_nan=False))
    return int("states" in result and not result["scfSuccesses"])


if __name__=="__main__":
    try:
        raise SystemExit(main())
    except (ValueError,TypeError,KeyError,OSError,RuntimeError,IndexError) as exc:
        print(problem(exc),file=sys.stderr)
        raise SystemExit(2)

