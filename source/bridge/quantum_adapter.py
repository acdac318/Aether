"""One-qubit H2 shot VQE exchange. No credentials or cloud use by default."""
from pathlib import Path
import argparse
import json
import math
import os
import random
import re
import time


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read():
    path=Path('quantum.json')
    require(path.is_file() and not path.is_symlink() and path.stat().st_size<=65536,'Expected quantum.json')
    q=json.loads(path.read_bytes())
    require(q['format']=='aether.dispatch.v1' and q['adapter'] in
            ('stdlib','qiskit','pennylane','cirq','ibm'),'Unknown adapter')
    for k,lo,hi in [('shots',2,8192),('steps',0,30),('seed',0,2147483647)]:
        require(type(q[k]) is int and lo<=q[k]<=hi,k)
    require(q['totalShots']==(2+4*q['steps'])*q['shots']<=q['limits']['shots']<=10**7,'Shot limit')
    require(0<q['limits']['minutes']<=1440 and q['limits']['cores']>=1 and q['limits']['memoryGiB']>=1,'Limits')
    require(all(math.isfinite(v) for v in [q['theta'],q['distance'],*[q['hamiltonian'][k] for k in ('i','x','z')]])
            and .3<=q['distance']<=5,'Invalid one-qubit model')
    return q


def circuit(theta, axis):
    from qiskit import QuantumCircuit
    c=QuantumCircuit(1,1)
    c.ry(theta,0)
    if axis=='x':
        c.h(0)
    c.measure(0,0)
    return c


def measure(q, theta, axis, seed):
    n,adapter=q['shots'],q['adapter']
    if adapter=='stdlib':
        rng=random.Random(seed)
        prob=(1+(math.sin(theta) if axis=='x' else math.cos(theta)))/2
        zero=sum(rng.random()<prob for _ in range(n))
        return {'0':zero,'1':n-zero}
    if adapter=='qiskit':
        from qiskit.primitives import StatevectorSampler
        result=StatevectorSampler(seed=seed).run([circuit(theta,axis)], shots=n).result()
        return result[0].data.c.get_counts()
    if adapter=='cirq':
        import cirq
        bit=cirq.LineQubit(0)
        circ=cirq.Circuit(cirq.ry(theta)(bit))
        if axis=='x':
            circ.append(cirq.H(bit))
        circ.append(cirq.measure(bit,key='m'))
        hist=cirq.Simulator(seed=seed).run(circ,repetitions=n).histogram(key='m')
        return {str(k):int(v) for k,v in hist.items()}
    if adapter=='pennylane':
        import pennylane as qml
        device=qml.device('default.qubit',wires=1,seed=seed)
        @qml.qnode(device)
        def f():
            qml.RY(theta,wires=0)
            if axis=='x':
                qml.Hadamard(wires=0)
            return qml.counts(wires=[0])
        return {str(k):int(v) for k,v in qml.set_shots(f,shots=n)().items()}
    raise ValueError('No local simulator for this selection')


def evaluate(q,counts):
    h=q['hamiltonian']
    e=h['i']
    var=0
    for axis in 'xz':
        data=counts[axis]
        n=q['shots']
        require(set(data)<={'0','1'} and all(type(v) is int and v>=0 for v in data.values()) and
                sum(data.values())==n,'Shot count mismatch')
        mean=(2*data.get('0',0)-n)/n
        e+=h[axis]*mean
        var+=h[axis]**2*(1-mean*mean)/(n-1)
    return dict(energy=e,standardError=math.sqrt(var))


def simulate(q):
    deadline=time.monotonic()+q['limits']['minutes']*60
    samples=0
    def value(theta):
        nonlocal samples
        counts={}
        for axis in 'xz':
            require(time.monotonic()<deadline and samples<q['totalShots'],'Simulation budget exceeded')
            counts[axis]=measure(q,theta,axis,(q['seed']+samples//q['shots'])%2147483647)
            samples+=q['shots']
        return dict(counts=counts,**evaluate(q,counts))
    h=q['hamiltonian']
    step=.75/(abs(h['x'])+abs(h['z']))
    theta=0. if q['steps'] else q['theta']
    history=[]
    for i in range(q['steps']):
        a,b=value(theta+math.pi/2),value(theta-math.pi/2)
        grad=(a['energy']-b['energy'])/2
        history.append(dict(theta=theta,gradient=grad,plus=a['energy'],minus=b['energy']))
        theta-=step*grad
    result=value(theta)
    require(samples==q['totalShots'] and time.monotonic()<deadline,'Simulation budget mismatch')
    return dict(result,theta=theta,history=history,totalShots=samples,simulation=True)


def hardware(q,args):
    # An explicit, separately reviewed handoff. No persistent account configuration.
    require(q['adapter']=='ibm' and q['steps']==0 and q['hardware'] is True and
            args.submit_open_plan and args.confirm_authorized and args.confirm_shots==q['totalShots'] and
            args.backend and re.fullmatch(r'ibm_[a-zA-Z0-9_]+',args.backend),
            'Hardware disabled. Review the two circuits, backend, eligibility and quota before authorizing.')
    token,crn=os.environ.get('AETHER_IBM_TOKEN'),os.environ.get('AETHER_IBM_OPEN_CRN')
    require(token and crn and crn.startswith('crn:'),'Missing explicit account credentials')
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    service=QiskitRuntimeService(channel='ibm_quantum_platform',token=token,plans_preference=['open'])
    require(any(i.get('crn')==crn and i.get('plan')=='open' for i in service.instances()),
            'An exact Open Plan match is required')
    backend=service.backend(args.backend,instance=crn)
    require(service.active_instance()==crn,'Unexpected active instance')
    pm=generate_preset_pass_manager(optimization_level=1,backend=backend)
    pair=[pm.run(circuit(q['theta'],a)) for a in 'xz']
    sampler=SamplerV2(mode=backend,options={'max_execution_time':min(300,q['limits']['minutes']*60)})
    require(service.active_instance()==crn,'Instance changed')
    # Reserve before submission to prevent accidental repeated submission after interruption.
    with open('hardware-attempt.json','x',encoding='utf8') as stream:
        json.dump(dict(backend=args.backend,totalShots=q['totalShots']),stream)
    job=sampler.run(pair,shots=q['shots'])
    with open('hardware-job.json','x',encoding='utf8') as stream:
        json.dump(dict(backend=args.backend,jobId=job.job_id()),stream)
    result=job.result(timeout=q['limits']['minutes']*60)
    counts={axis:result[i].data.c.get_counts() for i,axis in enumerate('xz')}
    return dict(theta=q['theta'],counts=counts,totalShots=q['totalShots'],simulation=False,**evaluate(q,counts))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--submit-open-plan',action='store_true')
    parser.add_argument('--confirm-authorized',action='store_true')
    parser.add_argument('--confirm-shots',type=int)
    parser.add_argument('--backend')
    args=parser.parse_args()
    q=read()
    require(not Path('quantum-result.json').exists(),'Result already exists')
    remote=q['adapter']=='ibm'
    require(remote or not any(vars(args).values()),'Hardware flags are invalid for local simulation')
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','RAYON_NUM_THREADS'):
        os.environ[k]='1'
    result=hardware(q,args) if remote else simulate(q)
    result.update(format='aether.quantum-result.v1',adapter=q['adapter'],distance=q['distance'],energyUnit='Ha')
    with open('quantum-result.json','x',encoding='utf8') as f:
        json.dump(result,f,allow_nan=False)
    print('Energy',result['energy'],'Ha, standard error',result['standardError'],'Ha')


if __name__=='__main__':
    main()
