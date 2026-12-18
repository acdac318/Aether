"""Offline orbital basis snapshots, site assignments and RHF basis experiments."""
from collections.abc import Mapping
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import re
import time

ELEMENTS=("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
          "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La "
          "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
          "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()
LABELS="SPDFGHI"


def _check(ok,message):
    if not ok:
        raise ValueError(message)


def _number(x):
    return type(x) in (int,float) and math.isfinite(x)


def _sha(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()


def _validate(data):
    _check(isinstance(data,dict) and data and set(data)<=set(ELEMENTS),"Use element symbols H to Lr")
    for symbol,shells in data.items():
        _check(isinstance(shells,list) and 1<=len(shells)<=128,"Invalid orbital shells for "+symbol)
        total=0
        for s in shells:
            _check(isinstance(s,list) and 2<=len(s)<=129 and type(s[0]) is int and 0<=s[0]<=6,
                   "Use [l, [exponent, coefficient, ...], ...] with spherical l=0 to 6")
            total+=len(s)-1
            _check(total<=1000,"At most 1,000 primitives per element")
            for p in s[1:]:
                _check(isinstance(p,list) and 2<=len(p)<=13 and len(p)==len(s[1]) and
                       all(_number(x) and abs(x)<=1e12 for x in p) and p[0]>=1e-12,"Invalid Gaussian exponents or coefficients")
            _check(all(any(row[i]!=0 for row in s[1:]) for i in range(1,len(s[1]))),
                   "A contraction cannot have all zero coefficients")


class Basis(dict):
    """Map element symbols to spherical PySCF shells. Revalidate after edits on export."""

    def __init__(self,data,name="custom",source=None):
        super().__init__(deepcopy(data))
        _validate(self)
        self.name=name
        self.source=deepcopy(source) if source is not None else {"kind":"user"}

    @property
    def id(self):
        _validate(self)
        return "custom-"+_sha(self)[:16]

    def settings(self,molecule=None):
        return settings(self,molecule=molecule)

    def snapshot(self):
        _validate(self)
        return dict(format="aether.orbital-basis.v1",name=self.name,source=deepcopy(self.source),
                    elements=deepcopy(dict(self)),sha256=_sha(self))

    def save(self,path):
        """Save an exact JSON snapshot, or a Gaussian .gbs file for interchange."""
        target=Path(path)
        if target.suffix.lower()==".gbs":
            rows=[]
            for el,shells in self.snapshot()["elements"].items():
                rows.append(el+" 0")
                for shell in shells:
                    rows.append(f"{LABELS[shell[0]]} {len(shell)-1} 1.0")
                    rows.extend(" ".join(format(x,".17g") for x in p) for p in shell[1:])
                rows.append("****")
            text="\n".join(rows)
        else:
            text=json.dumps(self.snapshot(),indent=2,allow_nan=False)
        with target.open("x",encoding="utf-8") as stream:
            stream.write(text+"\n")
        return target

    def scaled(self,factor):
        """Multiply primitive exponents, leaving contraction coefficients unchanged."""
        _check(_number(factor) and factor>0,"Expected a positive exponent scale")
        data=deepcopy(dict(self))
        for shells in data.values():
            for shell in shells:
                for p in shell[1:]:
                    p[0]*=factor
        return Basis(data,self.name,dict(kind="scaled",scale=factor,parentSHA256=_sha(self)))

    def uncontract(self):
        from pyscf import gto
        data={el:gto.uncontracted_basis(value) for el,value in self.items()}
        return Basis(data,self.name,dict(kind="uncontracted",parentSHA256=_sha(self)))

    def optimize(self,molecule,**options):
        return optimize(molecule,basis=self,**options)


def _gaussian(text):
    lines=[]
    for n,line in enumerate(text.splitlines(),1):
        row=line.split("!",1)[0].split("#",1)[0].strip()
        if row:
            lines.append((n,row.split()))
    def num(token):
        return float(token.replace("D","E").replace("d","e"))
    i=0
    out={}
    symbol=None
    while i<len(lines):
        number,fields=lines[i]
        i+=1
        if fields==["****"]:
            symbol=None
            continue
        if symbol is None:
            _check(len(fields)==2 and fields[0].capitalize() in ELEMENTS and fields[1]=="0",
                   f"Expected Element 0 at line {number}. Only spherical orbital GBS data are supported")
            symbol=fields[0].capitalize()
            _check(symbol not in out,"Duplicate element "+symbol)
            out[symbol]=[]
            continue
        label=fields[0].upper()
        _check(len(fields)==3 and label in (*LABELS,"SP"),f"Invalid shell at line {number}")
        count=int(fields[1])
        scale=num(fields[2])
        _check(1<=count<=1000 and i+count<=len(lines) and math.isfinite(scale) and scale>0,
               f"Invalid shell length or scale at line {number}")
        primitives=[]
        for index,values in lines[i:i+count]:
            _check(2<=len(values)<=13 and (label!="SP" or len(values)==3),f"Invalid primitive at line {index}")
            primitives.append([num(values[0])*scale*scale,*map(num,values[1:])])
        i+=count
        if label=="SP":
            for angular in (0,1):
                out[symbol].append([angular,*[[p[0],p[angular+1]] for p in primitives]])
        else:
            out[symbol].append([LABELS.index(label),*primitives])
    _validate(out)
    return out


def load(path):
    """Read a local spherical Gaussian basis file or an Aether JSON basis snapshot."""
    f=Path(path)
    _check(f.is_file() and f.stat().st_size<=8*1024**2,"Use a local basis file up to 8 MiB")
    raw=f.read_bytes()
    text=raw.decode("utf-8-sig")
    if text.lstrip().startswith("{"):
        doc=json.loads(text)
        if doc.get("format")=="aether.orbital-basis.v1":
            _check(_sha(doc["elements"])==doc["sha256"],"Orbital basis snapshot checksum mismatch")
            return Basis(doc["elements"],doc["name"],doc["source"])
        return Basis(doc,f.stem,dict(kind="numeric",sha256=hashlib.sha256(raw).hexdigest()))
    return Basis(_gaussian(text),f.stem,dict(kind="Gaussian GBS",sha256=hashlib.sha256(raw).hexdigest()))


def fetch(name,elements=None,*,source="auto"):
    """Resolve local PySCF or Basis Set Exchange data without any web requests."""
    from pyscf import __version__,gto
    from pyscf.gto.basis import bse
    _check(isinstance(name,str) and source in ("auto","pyscf","bse"),"Expected a basis name and source")
    if name.startswith("bse:"):
        source="bse"
        name=name[4:]
    _check(re.fullmatch(r"[A-Za-z0-9+*() ,_.-]{1,90}",name) and ".." not in name and not Path(name).exists(),
           "Use a local catalog name. For files, call basis.load()")
    selection=[elements] if isinstance(elements,str) else list(elements) if elements is not None else ELEMENTS[:36]
    _check(selection and set(selection)<=set(ELEMENTS),"Use explicit element symbols")
    key=re.sub(r"[-_ ]","",name.lower())
    is_builtin=key in gto.basis.ALIAS or gto.basis._is_pople_basis(key)
    catalog="pyscf" if source=="pyscf" or (source=="auto" and is_builtin) else "bse"
    db=bse.basis_set_exchange
    if catalog=="bse":
        _check(db is not None,"Name absent from selected PySCF catalog. Optional basis_set_exchange is unavailable")
        actual={s.casefold():s for s in db.get_all_basis_names()}.get(name.casefold())
        _check(actual,"No such basis in local Basis Set Exchange")
        name=actual
    else:
        _check(is_builtin,"Unknown PySCF basis")
    out={}
    metadata=dict(kind=catalog,name=name,version=__version__ if catalog=="pyscf" else db.__version__,
                  missing=[],referenceKeys={})
    for el in dict.fromkeys(selection):
        try:
            if catalog=="bse":
                data=db.get_basis(name,elements=[el])
                _check(not any("ecp_potentials" in e for e in data["elements"].values()),
                       "This basis includes an ECP. Supply an explicit matched basis and potential")
                shells,refs=bse._orbital_basis(data)
                values=shells[el]
                metadata["referenceKeys"][el]=refs
            else:
                values=gto.basis.load(name,el)
            _validate({el:values})
            out[el]=values
        except (ValueError,KeyError,RuntimeError,IndexError,TypeError,AssertionError,OSError,NotImplementedError) as exc:
            if elements is not None:
                raise ValueError(f"{name} unavailable or unsupported for {el}: {exc}") from exc
            metadata["missing"].append(el)
    _check(out,"No supported orbital records found. Request explicit elements to inspect the error")
    return Basis(out,name,metadata)


def _molecule(molecule):
    if hasattr(molecule,"data") and callable(molecule.data):
        molecule=molecule.data()
    elif hasattr(molecule,"input") and isinstance(molecule.input,dict):
        molecule=molecule.input
    elif isinstance(molecule,list):
        molecule={"atoms":molecule}
    _check(isinstance(molecule,Mapping) and isinstance(molecule.get("atoms"),list) and
           1<=len(molecule["atoms"])<=5000,"Use a molecule with an atoms list in angstrom")
    atoms=molecule["atoms"]
    for a in atoms:
        _check(isinstance(a,Mapping) and a.get("el") in ELEMENTS and
               all(_number(a.get(k)) and abs(a[k])<=10000 for k in "xyz"),"Invalid atom")
    return dict(atoms=deepcopy(atoms),charge=molecule.get("charge",0),multiplicity=molecule.get("multiplicity",1))


def _resolve(value,elements):
    if isinstance(value,str):
        return fetch(value,elements=elements)
    orbital=value if isinstance(value,Basis) else Basis(value)
    if elements is None:
        return orbital
    _check(set(elements)<=set(orbital),"Missing basis data for "+", ".join(sorted(set(elements)-set(orbital))))
    return Basis({el:orbital[el] for el in elements},orbital.name,orbital.source)


def settings(assignment,molecule=None):
    """Create numeric customBases snapshots and element/one-based site basisMap overrides."""
    if isinstance(assignment,Basis) or isinstance(assignment,str) or (
            isinstance(assignment,dict) and "default" not in assignment and set(assignment)<=set(ELEMENTS)):
        assignment={"default":assignment}
    _check(isinstance(assignment,Mapping) and "default" in assignment,"Provide a default orbital basis")
    atoms=_molecule(molecule)["atoms"] if molecule is not None else []
    elements=list(dict.fromkeys(a["el"] for a in atoms))
    values={}
    for key,spec in assignment.items():
        _check(isinstance(key,str),"Element or atom:NUMBER key required")
        if key.startswith("atom:"):
            key=key[5:]
        _check(key=="default" or key in ELEMENTS or
               (re.fullmatch(r"[1-9][0-9]{0,3}",key) and 1<=int(key)<=len(atoms)),
               "Check basis assignment. Site indices need a molecule and start at one")
        _check(key not in values and (not atoms or key not in ELEMENTS or key in elements),"Unused or duplicate assignment")
        values[key]=spec
    snapshots={}
    mapping={}
    default=None
    for key,spec in values.items():
        if key=="default":
            used=[a["el"] for i,a in enumerate(atoms,1) if a["el"] not in values and str(i) not in values]
            required=list(dict.fromkeys(used)) or None
        elif key.isdigit():
            required=[atoms[int(key)-1]["el"]]
        else:
            required=[key]
        orbital=_resolve(spec,required)
        ident=orbital.id
        snapshots[ident]=deepcopy(dict(orbital))
        if key=="default":
            default=ident
        else:
            mapping[key]=ident
    _check(len(snapshots)<=64 and len(json.dumps(snapshots))<=1048576,
           "Select fewer elements or basis snapshots to fit 64 records and 1 MiB")
    return dict(basis=default,pyscf=dict(customBases=snapshots,basisMap=mapping))


class Optimization(dict):
    def settings(self):
        _check(self.get("selected") is not None,"No successful basis trial")
        return deepcopy(self["selected"]["settings"])


def optimize(molecule,target="energy",tolerance=1e-5,*,basis="sto-3g",ladder=None,max_trials=16,
             bounds=(.7,1.4)):
    """Compare a user ladder or vary one global exponent scale with bounded RHF trials."""
    from pyscf import gto,lib,scf,__version__
    import numpy as np
    mol=_molecule(molecule)
    atoms=mol["atoms"]
    _check(target=="energy" and _number(tolerance) and 1e-10<=tolerance<=.01,
           "Only RHF total energy with 1e-10 to .01 Ha tolerance is supported")
    _check(1<=len(atoms)<=40 and type(max_trials) is int and 3<=max_trials<=32 and
           type(mol["charge"]) is int and abs(mol["charge"])<=20 and mol["multiplicity"]==1 and
           all(a["el"] in ELEMENTS[:36] for a in atoms),"Use a closed-shell H–Kr molecule with at most 40 atoms")
    labels=list(dict.fromkeys(a["el"] for a in atoms))
    coord=[(a["el"],tuple(a[k] for k in "xyz")) for a in atoms]
    ne=sum(ELEMENTS.index(a["el"])+1 for a in atoms)-mol["charge"]
    _check(ne>0 and ne%2==0 and all(math.dist(a[1],b[1])>.05 for i,a in enumerate(coord) for b in coord[:i]),
           "Check electron count and coordinates")
    history=[]
    inputs=[]
    search=dict(maxTrials=max_trials,scfToleranceHa=min(1e-10,tolerance*.01),maxCycles=80)
    candidates={}
    converged=False
    def trial(candidate,scale=None):
        row=dict(index=len(history),name=candidate.name,scale=scale,sha256=_sha(candidate),converged=False)
        history.append(row)
        start=time.perf_counter()
        try:
            system=gto.M(atom=coord,basis=dict(candidate),charge=mol["charge"],spin=0,verbose=0,
                         unit="Angstrom",max_memory=1024)
            nao=system.nao_nr()
            _check(ne//2<=nao<=180,"RHF basis must fit occupied space and stay within 180 AOs")
            mf=scf.RHF(system)
            mf.chkfile=None
            mf.max_cycle=search["maxCycles"]
            mf.conv_tol=search["scfToleranceHa"]
            _check(np.linalg.eigvalsh(mf.get_ovlp())[0]>1e-9,"Near-linear dependence")
            energy=float(mf.kernel())
            _check(mf.converged and math.isfinite(energy),"SCF failed to converge")
            row.update(converged=True,energyHa=energy,cycles=int(getattr(mf,"cycles",0)),basisFunctions=nao)
            candidates[row["index"]]=candidate
            return energy
        except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError) as exc:
            row["error"]=str(exc)[:200]
            return None
        finally:
            row["seconds"]=time.perf_counter()-start
    with lib.with_omp_threads(1):
        if ladder is not None:
            _check(isinstance(ladder,(list,tuple)) and 2<=len(ladder)<=max_trials,"Supply an ordered basis ladder")
            previous=None
            for entry in ladder:
                candidate=_resolve(entry,labels)
                _check(_sha(candidate) not in {r["sha256"] for r in history},"Repeated basis on ladder")
                inputs.append(candidate.snapshot())
                energy=trial(candidate)
                if energy is not None and previous is not None:
                    change=abs(energy-previous)
                    history[-1]["changeHa"]=change
                    if change<=tolerance:
                        converged=True
                        break
                previous=energy
        else:
            _check(len(bounds)==2 and all(_number(x) for x in bounds) and .1<=bounds[0]<1<bounds[1]<=5,
                   "Use positive bounds around 1 within 0.1–5")
            source=_resolve(basis,labels)
            inputs.append(source.snapshot())
            low,high=bounds
            search["initialBounds"]=list(bounds)
            ratio=(math.sqrt(5)-1)/2
            trial(source,1.)
            a,b=high-ratio*(high-low),low+ratio*(high-low)
            A,B=trial(source.scaled(a),a),trial(source.scaled(b),b)
            while A is not None and B is not None:
                if high-low<=.05 and abs(A-B)<=tolerance:
                    converged=True
                    break
                if len(history)>=max_trials:
                    break
                if A<B:
                    high,b,B=b,a,A
                    a=high-ratio*(high-low)
                    A=trial(source.scaled(a),a)
                else:
                    low,a,A=a,b,B
                    b=low+ratio*(high-low)
                    B=trial(source.scaled(b),b)
            search["finalBounds"]=[low,high]
            search["interiorDifferenceHa"]=abs(A-B) if A is not None and B is not None else None
            search["atSearchBoundary"]=low==bounds[0] or high==bounds[1]
            if search["atSearchBoundary"] or not history[0]["converged"]:
                converged=False
    valid=[r for r in history if r["converged"]]
    selected=None
    if valid:
        best=valid[-1] if ladder is not None else min(valid,key=lambda r:r["energyHa"])
        selected=dict(**best,settings=candidates[best["index"]].settings(mol))
    return Optimization(format="aether.basis-search.v1",molecule=mol,method="RHF",pyscf=__version__,
                        mode="ladder" if ladder is not None else "global-exponent-scale",target=target,
                        inputBases=inputs,search=search,toleranceHa=tolerance,converged=converged,
                        measurements=history,selected=selected,
                        scope="Finite-basis energy comparison only. Validate on separate molecules before reuse.")

