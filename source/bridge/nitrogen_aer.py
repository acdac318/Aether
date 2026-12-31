"""Local IBM Qiskit Aer N2 circuits. No credentials, hardware or network calls."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[name]='1'
import hashlib
import json
import math
from pathlib import Path
import sys
import time

ABC='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'
SOURCE=Path(__file__).resolve().parents[1]/'examples'/'nitrogen-sqd.json'

def circuit(point):
    from qiskit import QuantumCircuit
    import numpy as np
    # Six-qubit index register, i -> labels[i] (12-bit determinant). Build
    # signed first-order coefficients solely from H, not its eigenvectors.
    h=np.zeros((56,56))
    for i,j,v in point['upper']:
        h[i,j]=h[j,i]=v
    amps=np.zeros(64)
    amps[0]=1.
    amps[1:56]=h[1:,0]/np.minimum(h[0,0]-h.diagonal()[1:],-1.e-6)
    amps/=np.linalg.norm(amps)
    qc=QuantumCircuit(6)
    # Binary tree of uniformly controlled RY's, unrolled via cyclic Gray
    # code. Every circuit consists of native Ry/CX gates and measurements.
    for bit in reversed(range(6)):
        blocks=amps.reshape(-1,2,2**bit)
        p=np.linalg.norm(blocks,axis=2) if bit else blocks[:,:,0]
        angles=2*np.arctan2(p[:,1],p[:,0])
        m=len(angles)
        gray=[i^(i>>1) for i in range(m)]+[0]
        for j,g in enumerate(gray[:-1]):
            theta=sum((-1 if (k&g).bit_count()%2 else 1)*v for k,v in enumerate(angles))/m
            if theta:qc.ry(float(theta),bit)
            if m>1:qc.cx(bit+(g^gray[j+1]).bit_length(),bit)
    return qc,amps

def sampling_circuit(plan):
    """Rebuild only fixed Ry/CX sampling circuits, never execute QASM from jobs."""
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Statevector
    if not isinstance(plan,dict) or set(plan)!={'qubits','map','gates'}:
        raise ValueError('Invalid N2 sampling plan')
    n,mapping,gates=plan['qubits'],plan['map'],plan['gates']
    if (type(n)!=int or not 1<=n<=6 or not isinstance(mapping,list)
            or not 1<=len(mapping)<=min(56,1<<n)
            or not all(type(j)==int and 0<=j<56 for j in mapping)
            or len(mapping)!=len(set(mapping)) or not isinstance(gates,list) or len(gates)>125):
        raise ValueError('Invalid N2 sampling register')
    # Keep the existing six-wire transport for old clients. Upper wires stay |0>.
    qc=QuantumCircuit(6)
    for gate in gates:
        if not isinstance(gate,list) or len(gate)!=3:
            raise ValueError('Invalid gate')
        name,a,b=gate
        if type(a)!=int or not 0<=a<n:
            raise ValueError('Invalid wire')
        if name=='ry' and type(b) in (int,float) and abs(b)<=100:
            qc.ry(b,a)
        elif name=='cx' and type(b)==int and 0<=b<n and a!=b:
            qc.cx(a,b)
        else:
            raise ValueError('Invalid gate or parameter')
    probabilities=Statevector.from_instruction(qc).probabilities()
    if probabilities[len(mapping):].sum()>1.e-20:
        raise ValueError('Circuit populates an unmapped state')
    decoded=[0.]*56
    for k,j in enumerate(mapping):
        decoded[j]=float(probabilities[k])
    return qc,decoded

def sample(seed,shots,verify=False,plans=None):
    import numpy as np
    import qiskit,qiskit_aer
    from qiskit_aer import AerSimulator
    start=time.perf_counter()
    raw=SOURCE.read_bytes()
    data=json.loads(raw)
    if data['format']!='aether.n2.v1' or len(data['points'])!=20:raise ValueError('N2 integral data mismatch')
    circuits=[]
    worst=0.
    probabilities=[]
    if plans is not None and (not isinstance(plans,list) or len(plans)!=len(data['points'])):
        raise ValueError('Expected 20 N2 circuits')
    for i,p in enumerate(data['points']):
        if plans is None:
            qc,amps=circuit(p)
        else:
            qc,pop=sampling_circuit(plans[i])
            probabilities.append(pop)
        if verify and plans is None:
            from qiskit.quantum_info import Statevector
            worst=max(worst,float(abs(Statevector.from_instruction(qc).data-amps).max()))
            np.testing.assert_allclose(amps[:56]**2,p['prob'],atol=1.e-12,rtol=0.)
            if worst>1.e-12:raise ValueError('Circuit preparation error')
        qc.measure_all()
        circuits.append(qc)
    simulator=AerSimulator(method='statevector',device='CPU',max_parallel_threads=1)
    result=simulator.run(circuits,shots=shots,memory=True,seed_simulator=seed).result()
    if not result.success:raise RuntimeError('Aer simulation failed')
    runs=[]
    for i in range(len(circuits)):
        reg=[int(v,2) for v in result.get_memory(i)]
        if plans is not None:
            reg=[plans[i]['map'][j] for j in reg]
        if len(reg)!=shots or max(reg)>=56:raise ValueError('Invalid N2 determinant index')
        runs.append(''.join(ABC[j] for j in reg))
    output=dict(format='aether.nitrogen-aer.v1',kind='n2Aer',backend='Qiskit Aer',method='statevector',
                qiskit=qiskit.__version__,aer=qiskit_aer.__version__,qubits=6,seed=seed,shots=shots,
                sourceSHA256=hashlib.sha256(raw.replace(b'\r\n',b'\n')).hexdigest(),
                elapsedSeconds=time.perf_counter()-start,measurements=runs,maxAmplitudeError=worst if verify else None)
    if plans is not None:
        output.update(probabilities=probabilities,activeQubits=[plan['qubits'] for plan in plans])
    return output

def calculate(job):
    if (set(job)-{'circuits'}!={'kind','seed','shots','cores','memoryMB','maxSeconds'} or job['kind']!='n2Aer'
        or type(job['seed'])!=int or not 42<=job['seed']<=47 or type(job['shots'])!=int
        or job['shots'] not in (32,64,256,1024) or job['cores']!=1
        or job['memoryMB']!=512 or job['maxSeconds']!=90):raise ValueError('Invalid N2 lesson settings')
    return sample(job['seed'],job['shots'],plans=job.get('circuits'))

if __name__=='__main__':
    if sys.argv[1:]==['--regenerate']:
        payload=[sample(i,1024,True) for i in range(42,48)]
        (SOURCE.parent/'nitrogen-aer.json').write_text(json.dumps(payload,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
        print(payload[0]['qiskit'],payload[0]['aer'],max(p['maxAmplitudeError'] for p in payload))
    elif not sys.argv[1:]:
        print(json.dumps(calculate(json.loads(sys.stdin.buffer.read(128001))),allow_nan=False))
    else:raise ValueError('Unknown option')
