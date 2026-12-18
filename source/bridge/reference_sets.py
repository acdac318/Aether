"""Read numeric records from a local Psi4 database, without importing any database code."""
import argparse, json, hashlib, re
from pathlib import Path

def extract(path):
    db=path.stem
    raw=path.read_bytes()
    text=raw.decode('utf-8')
    energies={int(i):float(v) for i,v in re.findall(r"^BIND\[.*?dbse,\s*'?(\d+)'?\s*\)\]\s*=\s*([-.\d]+)",text,re.M)}
    geometries={}
    for key,body in re.findall(r"""^GEOS\[.*?dbse,\s*['"]([^'"]+)['"]\s*\)\]\s*=\s*qcdb.Molecule\(\"\"\"(.*?)\"\"\"\)""",text,re.M|re.S):
        if 'units angstrom' not in body.lower(): raise ValueError('Unknown units '+key)
        fragments=[]
        for frag in body.lower().split('units angstrom')[0].strip().split('--'):
            lines=[line.split() for line in frag.splitlines() if line.strip() and not line.lstrip().startswith('#')]
            q,m=map(int,lines[0])
            atoms=[dict(el=el.capitalize(),x=float(x),y=float(y),z=float(z)) for el,x,y,z in lines[1:]]
            fragments.append(dict(charge=q,multiplicity=m,atoms=atoms))
        geometries[key]=fragments
    count=66 if db=='S66' else 38
    if set(energies)!=set(range(1,count+1)): raise ValueError('Check BIND identifiers for '+db)
    active={int(i):re.findall(r"dbse,\s*'([^']+)'",body) for i,body in re.findall(r"^ACTV\[.*?dbse,\s*(\d+)\)\]\s*=\s*\[(.*?)\]",text,re.M|re.S)}
    weights={int(i):[int(v) for v in values.split(',')] for i,values in re.findall(r"^RXNM\[.*?dbse,\s*(\d+)\)\].*?\,\s*\[([-+0-9, ]+)\]",text,re.M)}
    cases=[]
    for i,ref in sorted(energies.items()):
        if db=='S66':
            a,b=geometries[str(i)]
            if any(f['charge'] or f['multiplicity']!=1 for f in (a,b)): raise ValueError('Expected neutral singlets')
            terms=[dict(atoms=a['atoms']+b['atoms'],charge=0,multiplicity=1,coefficient=1),
                   dict(a,coefficient=-1),dict(b,coefficient=-1)]
        else:
            if len(active[i])!=len(weights[i]) or not active[i]: raise ValueError('Reaction matrix '+str(i))
            terms=[]
            for key,w in zip(active[i],weights[i]):
                g,=geometries[key]
                terms.append(dict(g,coefficient=w))
        balance={}
        for t in terms:
            for atom in t['atoms']:
                el=atom['el']
                balance[el]=balance.get(el,0)+t['coefficient']
        if any(balance.values()) or sum(t['charge']*t['coefficient'] for t in terms):
            raise ValueError('Unbalanced '+db+str(i))
        cases.append(dict(id=db+'-'+str(i),reference=ref,terms=terms))
    return cases,db+'.py sha256='+hashlib.sha256(raw).hexdigest()

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('db',type=Path,help='Psi4 share/psi4/databases')
    p.add_argument('set',choices=('S66','BH76'))
    p.add_argument('--method',default='hf')
    p.add_argument('--basis',default='sto-3g')
    a=p.parse_args()
    s66=a.set=='S66'
    cases=[]
    sources=['Psi4 local database', 'Rezac et al. JCTC 7 2427 (2011), no counterpoise' if s66 else 'Truhlar HTBH38 + NHTBH38, Psi4 reference edition (not GMTKN55)']
    for name in (['S66'] if s66 else ['HTBH','NHTBH']):
        rows,digest=extract(a.db/(name+'.py'))
        cases.extend(rows)
        sources.append(digest)
    print(json.dumps(dict(format='aether.benchmark-set.v1',name=a.set,source=' | '.join(sources),purpose='theory',
                          unit='kcal/mol',method=a.method,basis=a.basis,cases=cases),allow_nan=False))
