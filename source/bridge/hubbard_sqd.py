"""Sample-based diagonalization of a half-filled four-site open Hubbard chain."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path



def circuit(u, layers=12):
    import numpy as np
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import XXPlusYYGate
    q = QuantumCircuit(8, 8, name=f'chain_U{u}')
    # Prepare the two lowest hopping orbitals in each spin sector by QR.
    a = np.diag([-1.]*3, 1)
    occ = np.linalg.eigh(a+a.T)[1][:,:2].copy()
    angles = []
    for j in range(2):
        for k in range(3,j,-1):
            theta = np.arctan2(occ[k,j], occ[k-1,j])
            c,s = np.cos(theta),np.sin(theta)
            occ[k-1:k+1] = np.array([[c,s],[-s,c]]) @ occ[k-1:k+1]
            angles.append((k-1,k,float(theta)))
    for offset in [0,4]:
        q.x(offset)
        q.x(offset+1)
        for a,b,theta in reversed(angles):
            q.append(XXPlusYYGate(2*theta,math.pi/2), [offset+a,offset+b])
    # Finite-time interaction ramp. Total particle number is fixed so on-site
    # Z terms produce only a global phase. Symmetric even/odd hopping split.
    if u:
        dt=3./layers
        for step in range(layers):
            angle=dt*u*(step+.5)/layers/4
            for i in range(4):q.rzz(angle,i,i+4)
            for spin in [0,4]:
                for i,weight in [(0,.5),(2,.5),(1,1.),(0,.5),(2,.5)]:
                    q.append(XXPlusYYGate(-2*dt*weight),[spin+i,spin+i+1])
            for i in range(4):q.rzz(angle,i,i+4)
    return q


def sample(folder):
    from qiskit import transpile,qasm2
    from qiskit_aer import AerSimulator
    import numpy as np
    backend=AerSimulator(method='statevector',max_parallel_threads=2)
    folder.mkdir(parents=True,exist_ok=False)
    rows=[]
    diagnostics=[]
    for u in (0,2,4,8,16):
        qc=circuit(u)
        state=transpile(qc,basis_gates=['u3','cx'],optimization_level=2,seed_transpiler=71)
        state.save_statevector()
        psi=np.asarray(backend.run(state).result().get_statevector())
        qc.measure(range(8),range(8))
        compiled=transpile(qc,basis_gates=['u3','cx'],optimization_level=2,seed_transpiler=71)
        (folder/f'U{u}.qasm').write_text(qasm2.dumps(compiled),encoding='utf8')
        counts=backend.run(compiled,shots=8192,seed_simulator=71+u,memory=True).result().get_memory()
        # Encode raw chronological shot order only, in [0,255].
        rows.append(dict(u=u,shots=[int(b,2) for b in counts]))
        ids,h,d=matrix(u)
        v=psi[ids]
        if not np.isclose(np.linalg.norm(v),1):raise ValueError('Wrong spin sector')
        mean=float(np.vdot(v,h@v).real)
        if not u and abs(mean+2*math.sqrt(5))>1.e-10:raise ValueError('Incorrect free state')
        diagnostics.append(dict(u=u,cx=compiled.count_ops().get('cx',0),depth=compiled.depth(),trial=mean))
    save(folder/'packet.json',validate(dict(format='aether.hubbard.v1',rows=rows)))
    save(folder/'trial.json',diagnostics)


def validate(data):
    if set(data)!={'format','rows'} or data['format']!='aether.hubbard.v1' or len(data['rows'])!=5:
        raise ValueError('Wrong chain packet')
    for u,row in zip([0,2,4,8,16],data['rows']):
        if set(row)!={'u','shots'} or type(row['u']) is not int or row['u']!=u or len(row['shots'])!=8192:
            raise ValueError('Wrong chain experiment')
        for b in row['shots']:
            if (type(b) is not int or not 0<=b<256 or bin(b&15).count('1')!=2 or bin(b>>4).count('1')!=2):
                raise ValueError('Wrong spin sector')
    return data


def matrix(u):
    import numpy as np
    strings=[x for x in range(16) if bin(x).count('1')==2]
    ids=[i+(j<<4) for j in strings for i in strings]
    # Open boundaries and adjacent equal-spin modes make all allowed
    # hopping signs negative in this ordered basis.
    d=np.array([bin((x>>4)&x).count('1') for x in ids],dtype=float)
    h=np.diag(u*d)
    for i,x in enumerate(ids):
        for k in (0,1,2,4,5,6):
            if ((x>>k)&3) in (1,2):h[i,ids.index(x^(3<<k))]=-1.
    return ids,h,d


def solve(data):
    import numpy as np
    rows=[]
    for row in validate(data)['rows']:
        ids,h,d=matrix(row['u'])
        def ground(ix):
            ev,v=np.linalg.eigh(h[np.ix_(ix,ix)])
            return float(ev[0]),float((v[:,0]**2)@d[ix]/4)
        full,occ=ground(list(range(36)))
        steps=[]
        for n in (8,32,128,512,2048,8192):
            # Strict SQD: no unseen determinant, no spin-swap completion.
            ix=sorted({ids.index(s) for s in row['shots'][:n]})
            energy,value=ground(ix)
            steps.append(dict(shots=n,dim=len(ix),energy=energy,error=energy-full,double=value))
        rows.append(dict(u=row['u'],exact=full,double=occ,steps=steps))
    return dict(format='aether.hubbard.result.v1',packet=digest(data),rows=rows)


def save(path,value):
    with path.open('x',encoding='utf8') as f:json.dump(value,f,allow_nan=False)


def digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def check(folder):
    import numpy as np
    from pyscf import fci,lib
    lib.num_threads(1)
    data=json.loads((folder/'packet.json').read_text())
    answer=json.loads((folder/'solution.json').read_text())
    local=solve(data)
    if answer['packet']!=local['packet'] or len(answer['rows'])!=len(local['rows']):raise ValueError('Wrong packet')
    trial=json.loads((folder/'trial.json').read_text())
    rows=[]
    for result,expected,q in zip(answer['rows'],local['rows'],trial):
        u=result['u']
        h=np.diag([-1.]*3,1)
        v=np.zeros((4,)*4)
        for i in range(4):v[i,i,i,i]=u
        ref=fci.direct_spin1.kernel(h+h.T,v,4,(2,2),tol=1.e-13)[0]
        if (abs(ref-result['exact'])>1.e-10 or u!=expected['u'] or len(result['steps'])!=6 or
            abs(expected['double']-result['double'])>1.e-10):raise ValueError('Reference mismatch')
        for a,b in zip(result['steps'],expected['steps']):
            if a['error'] < -1.e-10 or any(abs(a[k]-b[k])>1.e-9 for k in b):
                raise ValueError('Unexpected SQD result')
            rows.append(dict(U_over_t=u,**a,exact=result['exact'],FCI=ref,exact_double=result['double'],trial=q['trial']))
        print(u,round(ref,9),round(result['double'],6),[(s['dim'],round(s['error'],6)) for s in result['steps']])
    with (folder/'chain.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    print('Max |exact - independent FCI|:',max(abs(t['FCI']-t['exact']) for t in rows))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['sample','local','check'])
    p.add_argument('folder',type=Path)
    a=p.parse_args()
    if a.stage=='sample':sample(a.folder)
    elif a.stage=='local':save(a.folder/'solution.json',solve(json.loads((a.folder/'packet.json').read_text())))
    else:check(a.folder)
