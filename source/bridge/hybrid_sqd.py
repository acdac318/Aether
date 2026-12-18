"""Aether small active-space hybrid SQD. All quantum credentials stay on the client."""
import argparse
import hashlib
import itertools
import json
import math
import pathlib
import re
import sys




def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False,
                                     separators=(',', ':')).encode()).hexdigest()


def prepare(atom, basis, frozen, orbitals):
    import numpy as np
    from pyscf import ao2mo, fci, gto, lib, mcscf, scf
    lib.num_threads(2)
    mol = gto.M(atom=atom, unit="Angstrom", basis=basis, spin=0, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-11
    mf.max_cycle = 100
    if not (0 <= frozen and 0 < mol.nelectron - 2*frozen < 2*orbitals and orbitals<=10):
        raise ValueError("Check frozen and active space")
    energy = mf.kernel()
    if not mf.converged:
        raise ValueError("RHF did not converge")
    electrons = mol.nelectron - 2*frozen
    if not (0 <= frozen and 0 < electrons < 2*orbitals and
            frozen+orbitals <= len(mf.mo_energy) and math.comb(orbitals, electrons//2)**2 <= 20000):
        raise ValueError("Invalid or oversized dense verification space")
    cas = mcscf.CASCI(mf, orbitals, electrons)
    cas.fcisolver = fci.direct_spin0.FCI(mol)
    cas.fcisolver.max_space = 80
    cas.fcisolver.conv_tol = 1e-11
    cas.fcisolver.max_cycle = 350
    cas.canonicalization = False
    h1, core = cas.get_h1eff()
    eri = ao2mo.restore(1, cas.get_h2eff(), orbitals)
    reference = cas.kernel()[0]
    if not cas.converged:
        raise ValueError("CASCI reference did not converge")
    return dict(n=orbitals, pairs=electrons//2, h1=h1.tolist(), eri=eri.tolist(),
                core=float(core), hf=float(energy)), float(reference)


def prepare_scan(distances, basis, element, frozen, orbitals):
    rows, refs = [], []
    for r in distances:
        if not (0 < r < 100 and re.fullmatch(r'[A-Z][a-z]?', element)):
            raise ValueError("Invalid dimer")
        item, energy = prepare([(element,(0,0,0)),(element,(0,0,r))], basis, frozen, orbitals)
        item.update(angstrom=r)
        rows.append(item)
        refs.append(energy)
        print(json.dumps(dict(angstrom=r, RHF=item['hf'], CASCI=energy)),file=sys.stderr,flush=True)
    model=dict(format="aether.integrals.v1", element=element, basis=basis, frozen=frozen, rows=rows)
    return dict(model=model, fingerprint=digest(model), casci=refs)


def prepare_job(job):
    if job["format"]!="aether.hybrid.v1" or job['basis'] not in ('sto-3g','3-21g','6-31g'):
        raise ValueError('job format or basis')
    symbols=[a['el'] for a in job['atoms']]
    if not all(re.fullmatch('[A-Z][a-z]?',s) for s in symbols):raise ValueError('element')
    import numpy as np
    xyz=np.asarray([[a[k] for k in ('x','y','z')] for a in job['atoms']],float)
    move,fix=job['moving'],job['fixed']
    axis=xyz[move]-xyz[fix]
    length=np.linalg.norm(axis)
    if not (length>1.e-6 and np.isfinite(xyz).all()):raise ValueError('bond')
    rows,refs=[],[]
    for r in job['distances']:
        if not 0<r<100:raise ValueError("distance")
        coord=xyz.copy()
        coord[move]=xyz[fix]+r*axis/length
        row,ref=prepare(list(zip(symbols,coord.tolist())),job['basis'],job['frozen'],job['orbitals'])
        rows.append(dict(row,angstrom=r))
        refs.append(ref)
    model=dict(format="aether.integrals.v1",basis=job['basis'],frozen=job['frozen'],rows=rows)
    return dict(model=model,fingerprint=digest(model),casci=refs)


def exchange(model,shots):
    # Aether's external measurement format, with a circuit-level identity check.
    from qiskit import qasm2,transpile
    rows=[]
    for r in model['rows']:
        q=transpile(circuit(r),basis_gates=['u3','cx'],optimization_level=1,seed_transpiler=27)
        rows.append(dict(qasm=qasm2.dumps(q),twoQubitGates=q.count_ops().get('cx',0)))
    return dict(format='aether.measurements.v1',model=digest(model),shots=shots,circuits=rows)


def external(expected,actual):
    if (any(expected[k]!=actual[k] for k in ['format','model','shots']) or
        len(expected['circuits'])!=len(actual['circuits']) or
        any(a['qasm']!=b['qasm'] for a,b in zip(expected['circuits'],actual['circuits']))):
        raise ValueError('Wrong measurement input')
    return dict(format='aether.sqd.samples.v1',model=expected['model'],source='external',
                shots=actual['shots'],counts=[r['counts'] for r in actual['circuits']])


def pair_parameters(row):
    # Two-configuration estimates of the mixing angle. No reference CI vector or
    # eigenvalue is used. Pair disjoint occupied and virtual orbitals greedily.
    n, p = row["n"], row["pairs"]
    import numpy as np
    h, v = np.array(row["h1"]), np.array(row["eri"])
    def diagonal(occ):
        return (2*sum(h[i,i] for i in occ) +
                sum(2*v[i,i,j,j]-v[i,j,j,i] for i in occ for j in occ))
    occ=set(range(p))
    e0=diagonal(occ)
    candidates=[]
    for i in range(p):
        for a in range(p,n):
            coupling=abs(v[i,a,i,a])
            delta=diagonal(occ-{i}|{a})-e0
            theta=.5*math.atan2(2*coupling,delta)
            candidates.append((theta,i,a))
    selected=[]
    used=set()
    for theta,i,a in sorted(candidates,reverse=True):
        if i in used or a in used: continue
        used.update((i,a))
        selected.append((i,a,theta))
    return selected


def circuit(row):
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import XXPlusYYGate
    n,p=row['n'],row['pairs']
    q=QuantumCircuit(2*n,2*n,name='pair')
    # Bit i represents alpha occupation i. Bit i+n represents beta occupation i.
    for spin in (0,n):
        for i in range(p): q.x(spin+i)
    for i,a,theta in pair_parameters(row):
        q.ry(-2*theta,a)
        q.cx(a,n+a)
        q.cx(a,i)
        q.cx(n+a,n+i)
    for start,end in ((0,p),(p,n)):
        for j in reversed(range(start,end-1)):
            for spin in (0,n):
                q.append(XXPlusYYGate(.58,math.pi/2),[spin+j,spin+j+1])
    q.measure(range(2*n),range(2*n))
    return q


def aer(model, shots):
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    if not 1<=shots<=1000000 or max(r['n'] for r in model['rows'])>10:
        raise ValueError("Local Aer statevector memory / shots")
    b=AerSimulator(method="statevector",max_parallel_threads=2)
    qs=[circuit(r) for r in model['rows']]
    compiled=transpile(qs,b,seed_transpiler=27,optimization_level=1,num_processes=1)
    result=b.run(compiled,shots=shots,seed_simulator=27).result()
    return dict(format='aether.sqd.samples.v1',source='Aer',model=digest(model),shots=shots,
                counts=[result.get_counts(i) for i in range(len(qs))])


def read(path):
    return json.loads(pathlib.Path(path).read_text(encoding="utf8"))


def save(path,data):
    with pathlib.Path(path).open("x",encoding="utf8") as f:
        json.dump(data,f,allow_nan=False,separators=(',',':'))



def packet(inp, samples):
    model=inp['model']
    if samples['format']!='aether.sqd.samples.v1' or samples['model']!=digest(model) or samples['model']!=inp['fingerprint']:
        raise ValueError("mismatched samples/model")
    if samples['source'] not in ('Aer','Aer-readout','external') or len(model['rows'])!=len(samples['counts']):
        raise ValueError("samples")
    rows=[]
    for row,hist in zip(model['rows'],samples['counts']):
        n,p=row['n'],row['pairs']
        if (type(n)!=int or type(p)!=int or not 0<p<n<=10 or math.comb(n,p)**2>20000
            or type(samples['shots'])!=int or not 0<samples['shots']<=1000000):
            raise ValueError("size")
        out={'n':n,'pairs':p}
        for key,shape in [('h1',(n,n)),('eri',(n,n,n,n)),('hf',()),('core',()),('angstrom',())]:
            def numeric(x,dims):
                if dims:
                    if not isinstance(x,list) or len(x)!=dims[0]:raise ValueError('shape')
                    return [numeric(v,dims[1:]) for v in x]
                if type(x) not in (int,float) or not math.isfinite(x):raise ValueError('integrals')
                return x
            out[key]=numeric(row[key],shape)
        if not all(re.fullmatch('[01]{%d}'%(2*n),bits) and type(v)==int and v>0 for bits,v in hist.items()) or sum(hist.values())!=samples['shots']:
            raise ValueError("counts")
        out['counts']=hist
        rows.append(out)
    # Deliberately whitelist all fields, without client metadata, orbitals or CASCI reference.
    return dict(format="aether.sqd.packet.v1",rows=rows,model=samples['model'],source=samples['source'])


def operators(row):
    """Factor the two-spin Hamiltonian into single-spin transitions L[p,q].
    Only construct columns selected by the sampler and the residual.
    """
    import numpy as np
    n,p=row['n'],row['pairs']
    h=np.array(row['h1'])
    v=np.array(row['eri'])
    strings=sorted(sum(1<<j for j in bit) for bit in itertools.combinations(range(n),p))
    index={m:i for i,m in enumerate(strings)}
    m=len(index)
    link=np.zeros((n,n,m,m))
    for b,bits in enumerate(strings):
        for j in range(n):
            if not (bits>>j)&1: continue
            x=bits^(1<<j)
            for i in range(n):
                if (x>>i)&1: continue
                sign=(-1)**(bin(x&((1<<i)-1)).count('1')+bin(x&((1<<j)-1)).count('1'))
                link[i,j,index[x|(1<<i)],b]=sign
    L=link.reshape(n*n,m,m)
    V=(v.reshape(n*n,n*n)@L.reshape(n*n,-1)).reshape(n*n,m,m)
    one=(h-.5*np.einsum('pqqs->ps',v)).reshape(-1)@L.reshape(n*n,-1)
    A=one.reshape(m,m)+.5*(L@V).sum(axis=0)
    single=np.diag(A)
    diag=(single[:,None]+single[None,:]+np.diagonal(L,axis1=1,axis2=2).T@
          np.diagonal(V,axis1=1,axis2=2)+row['core']).ravel()
    if abs(diag[0]-row['hf'])>1e-8: raise ValueError("HF convention")
    def columns(ids):
        out=np.empty((len(ids),m*m))
        for k,j in enumerate(ids):
            a,b=divmod(int(j),m)
            C=L[:,:,a].T@V[:,:,b]
            C[:,b]+=A[:,a]
            C[a,:]+=A[:,b]
            C[a,b]+=row['core']
            out[k]=C.ravel()
        return out.T
    return index,diag,columns


def diagonalize(row, control=False):
    # Read the two sectors in Qiskit's displayed order (beta, alpha).
    import numpy as np
    idx,diag,columns=operators(row)
    m=len(idx)
    n=row['n']
    counts=row['counts']
    seeds={}
    for bits,weight in counts.items():
        a,b=int(bits[n:],2),int(bits[:n],2)
        if a in idx and b in idx:
            seeds[idx[a]*m+idx[b]]=weight
    if not seeds:raise ValueError('No valid measured configurations')
    # A low Ritz residual can belong to a disconnected excited sector.
    # Span the paired determinants at every geometry before adding sampled ones.
    chosen={i*(m+1) for i in range(m)}
    if not control:
        for i in sorted(seeds,key=lambda x:(-seeds[x],x))[:64]:
            chosen.update((i,i%m*m+i//m))
    ids=sorted(chosen)
    cols=columns(ids)
    history=[]
    for iteration in range(7):
        H=cols[ids,:]
        if np.max(abs(H-H.T))>1e-9: raise ValueError("projected symmetry")
        values,vecs=np.linalg.eigh(H)
        energy=values[0]
        residual=cols@vecs[:,0]
        residual[ids]-=energy*vecs[:,0]
        norm=np.linalg.norm(residual)
        history.append(dict(det=len(ids),energy=float(energy),residual=float(norm)))
        if norm<1.e-8 or len(ids)>=896 or iteration==6:break
        residual[ids]=0.
        importance=residual**2/np.maximum(abs(diag-energy),1.e-8)
        extra=[]
        # Keep spin-exchanged configurations together throughout.
        for j in np.argsort(-importance,kind='stable'):
            if importance[j]<1.e-19 or len(extra)>=128:break
            for i in [int(j),int(j%m*m+j//m)]:
                if i not in chosen:
                    chosen.add(i)
                    extra.append(i)
        if not extra:break
        cols=np.column_stack([cols,columns(extra)])
        ids.extend(extra)
    return dict(angstrom=row['angstrom'],hf=row['hf'],valid=sum(seeds.values()),
                shots=sum(counts.values()),distinct=len(seeds),dimension=len(diag),steps=history)


def solve(inp):
    if inp['format']!='aether.sqd.packet.v1':raise ValueError("packet format")
    return dict(format='aether.sqd.result.v1',packet=digest(inp),source=inp['source'],model=inp['model'],
                rows=[diagonalize(r) for r in inp['rows']])


def compare(inp,sol):
    if (sol['format']!='aether.sqd.result.v1' or digest(inp['model'])!=sol['model'] or
        len(sol['rows'])!=len(inp['casci'])):raise ValueError('unmatched reference')
    rows=[]
    for row,original,ref in zip(sol['rows'],inp['model']['rows'],inp['casci']):
        steps=row['steps']
        e=steps[-1]['energy']
        if (not math.isfinite(e) or e<ref-1.e-8 or row['angstrom']!=original['angstrom']
            or any(b['energy']>a['energy']+1.e-9 for a,b in zip(steps,steps[1:]))):
            raise ValueError("energy validation")
        rows.append(dict(angstrom=row['angstrom'],hf=row['hf'],seed=steps[0]['energy'],energy=e,
                         casci=ref,delta_mHa=1000*(e-ref),valid=row['valid'],shots=row['shots'],
                         selected=steps[-1]['det'],dimension=row['dimension'],residual=steps[-1]['residual']))
    return dict(source=sol['source'],model=sol['model'],rows=rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    p=parser.add_subparsers(dest='command',required=True)
    c=p.add_parser('job')
    c.add_argument('input');c.add_argument('output')
    c=p.add_parser('prepare')
    c.add_argument('output')
    c.add_argument('--distances',type=float,nargs='+',default=[.95,1.1,1.35,1.6,1.9,2.2,2.5])
    c.add_argument('--element',default='N')
    c.add_argument('--basis',default='sto-3g')
    c.add_argument('--freeze',type=int,default=2)
    c.add_argument('--orbitals',type=int,default=8)
    for mode in ['aer','packet','solve','compare']:
        c=p.add_parser(mode)
        c.add_argument('input')
        if mode=='aer': c.add_argument('--shots',type=int,default=8192)
        if mode=='packet': c.add_argument('samples')
        if mode=='compare': c.add_argument('solution')
        c.add_argument('output')
    a=parser.parse_args()
    if a.command=='job':
        save(a.output,prepare_job(read(a.input)))
    elif a.command=='prepare':
        save(a.output,prepare_scan(a.distances,a.basis,a.element,a.freeze,a.orbitals))
    else:
        inp=read(a.input) if a.input!='-' else json.load(sys.stdin)
        if a.command=='aer': out=aer(inp['model'],a.shots)
        if a.command=='packet': out=packet(inp,read(a.samples))
        if a.command=='solve': out=solve(inp)
        if a.command=='compare': out=compare(inp,read(a.solution))
        if a.output=='-':print(json.dumps(out,allow_nan=False))
        else:save(a.output,out)
