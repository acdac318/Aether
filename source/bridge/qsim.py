"""Replay Aether QPE circuits with local simulators. No credentials or cloud requests."""
import argparse
from importlib import metadata, util
import json
import math
from pathlib import Path
import random
import sys

PACKAGES={'qiskit':'qiskit','aer':'qiskit-aer','cirq':'cirq-core','pennylane':'pennylane','qulacs':'qulacs'}

def versions():
    v={'stdlib':sys.version.split()[0]}
    for name,pkg in PACKAGES.items():
        try:
            v[name]=metadata.version(pkg)
        except metadata.PackageNotFoundError:
            v[name]=None
    return v

def check(q):
    if q.get('format')!='aether.qpe.v1' or q.get('simulation') is not True:
        raise ValueError('Expected local aether.qpe.v1 JSON')
    b=q['bits']
    if type(b)!=int or not 2<=b<=12 or type(q['shots'])!=int or not 1<=q['shots']<=100000 or type(q['seed'])!=int or not 0<=q['seed']<2**31:
        raise ValueError('Invalid precision, seed or shots')
    if not -100<=q['minHa']<q['maxHa']<=100 or not 1<=len(q['gates'])<=160:
        raise ValueError('Invalid circuit bounds')
    for op,*args in q['gates']:
        n,d={'ry':(1,1),'p':(1,1),'cp':(2,1),'h':(1,0),'swap':(2,0)}[op]
        if (len(args)!=n+d or any(type(i)!=int or not 0<=i<=b for i in args[:n])
                or len(set(args[:n]))!=n or d and not abs(args[-1])<=7):
            raise ValueError('Invalid gate')
    if len(q['probabilities'])!=2**b or not all(0<=x<=1+1e-10 for x in q['probabilities']) or abs(sum(q['probabilities'])-1)>1e-9:
        raise ValueError('Invalid distribution')
    return b

def std(n,gates):
    from cmath import exp
    a=[0j]*(1<<n)
    a[0]=1
    for op,*args in gates:
        mask=1<<args[0]
        if op in ('p','cp'):
            if op=='cp':
                mask|=1<<args[1]
            v=exp(1j*args[-1])
            for j in range(len(a)):
                if j&mask==mask:
                    a[j]*=v
        elif op=='swap':
            other=1<<args[1]
            for j in range(len(a)):
                if j&mask and not j&other:
                    k=j^mask^other
                    a[k],a[j]=a[j],a[k]
        else:
            if op=='h':
                c=s=math.sqrt(.5)
            else:
                c,s=math.cos(args[1]/2),math.sin(args[1]/2)
            for j in range(len(a)):
                if not j&mask:
                    k=j|mask
                    u,v=a[j],a[k]
                    a[j],a[k]=(c*u+s*v,s*u-c*v) if op=='h' else (c*u-s*v,s*u+c*v)
    return [abs(x)**2 for x in a]

def simulate(name,n,gates):
    if name=='stdlib':
        return std(n,gates)
    if name in ('qiskit','aer'):
        from qiskit import QuantumCircuit
        c=QuantumCircuit(n)
        for op,*a in gates:
            if op=='cp':c.cp(a[2],*a[:2])
            elif op=='ry':c.ry(a[1],a[0])
            elif op=='p':c.p(a[1],a[0])
            elif op=='swap':c.swap(*a)
            else:c.h(*a)
        if name=='aer':
            from qiskit_aer import AerSimulator
            c.save_statevector()
            state=AerSimulator(method='statevector',device='CPU',max_parallel_threads=1).run(c).result().get_statevector()
        else:
            from qiskit.quantum_info import Statevector
            state=Statevector.from_instruction(c)
        return state.probabilities().tolist()
    if name=='cirq':
        import cirq as k
        import numpy as np
        w=k.LineQubit.range(n)
        c=k.Circuit()
        for op,*a in gates:
            if op=='cp':v=k.CZ(w[a[0]],w[a[1]])**(a[2]/math.pi)
            elif op=='ry':v=k.ry(a[1])(w[a[0]])
            elif op=='p':v=k.Z(w[a[0]])**(a[1]/math.pi)
            elif op=='swap':v=k.SWAP(w[a[0]],w[a[1]])
            else:v=k.H(w[a[0]])
            c.append(v)
        return (abs(k.Simulator(dtype=np.complex128).simulate(c,qubit_order=w[::-1]).final_state_vector)**2).tolist()
    if name=='pennylane':
        import pennylane as p
        device=p.device('default.qubit',wires=n)
        @p.qnode(device)
        def compute():
            for op,*a in gates:
                if op=='cp':p.ControlledPhaseShift(a[2],wires=a[:2])
                elif op=='ry':p.RY(a[1],wires=a[0])
                elif op=='p':p.PhaseShift(a[1],wires=a[0])
                elif op=='swap':p.SWAP(wires=a)
                else:p.Hadamard(wires=a[0])
            return p.probs(wires=list(reversed(range(n))))
        return compute().tolist()
    if name=='qulacs':
        from qulacs import QuantumState
        from qulacs.gate import DenseMatrix, H, SWAP, RY
        import cmath
        state=QuantumState(n)
        for op,*a in gates:
            if op in ('p','cp'):
                gate=DenseMatrix(a[-2],[[1.,0.],[0.,cmath.exp(1j*a[-1])]])
                if op=='cp':gate.add_control_qubit(a[0],1)
            elif op=='ry':gate=RY(a[0],-a[1])
            elif op=='swap':gate=SWAP(*a)
            else:gate=H(*a)
            gate.update_quantum_state(state)
        return (abs(state.get_vector())**2).tolist()
    raise ValueError('Unknown CPU backend')

def replay(q,backend):
    from collections import Counter
    b=check(q)
    n=1<<b
    prob=simulate(backend,b+1,q['gates'])
    marginal=[prob[i]+prob[n+i] for i in range(n)]
    if not all(math.isfinite(x) and x>=0 for x in marginal) or abs(sum(marginal)-1)>1e-9:
        raise ValueError('State norm failed')
    diff=max(abs(x-y) for x,y in zip(marginal,q['probabilities']))
    counts=Counter(random.Random(q['seed']).choices(range(n),marginal,k=q['shots']))
    mode=counts.most_common(1)[0][0]
    return dict(backend=backend,simulation=True,version=versions()[backend],shots=q['shots'],bits=b,seed=q['seed'],
                maxProbabilityError=diff,agrees=diff<=1e-9,modeHa=q['minHa']+mode*(q['maxHa']-q['minHa'])/n,
                counts={format(k,'0%db'%b):v for k,v in sorted(counts.items())})

def main():
    import os
    for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
        os.environ[k]='1'
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('input',type=Path,nargs='?')
    cli.add_argument('--backend',choices=['stdlib',*PACKAGES,'installed'],default='stdlib')
    cli.add_argument('--list',action='store_true')
    args=cli.parse_args()
    if args.list:
        print(json.dumps(versions()));return 0
    if not args.input or args.input.stat().st_size>2000000:
        cli.error('Supply a QPE result JSON file under 2 MB')
    q=json.loads(args.input.read_text(encoding='utf-8-sig'))
    names=[k for k,v in versions().items() if v] if args.backend=='installed' else [args.backend]
    results=[replay(q,name) for name in names]
    print(json.dumps(results,allow_nan=False))
    return 0 if all(row['agrees'] for row in results) else 2

if __name__=='__main__':
    sys.exit(main())
