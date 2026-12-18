"""Compile for a live IBM target and simulate readout locally. No QPU submission."""
import argparse
import contextlib
import io
import json
import logging
import os
from pathlib import Path
import re
import runpy
import sys
import warnings


def run(a):
    token=os.environ.pop("IBM_QUANTUM_API_KEY",None)
    inst=os.environ.pop("IBM_QUANTUM_CRN",None)
    if not token or not inst:
        raise ValueError("configuration")
    from qiskit_ibm_runtime import QiskitRuntimeService
    from qiskit import QuantumCircuit, transpile
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel,ReadoutError
    code=runpy.run_path(str(Path(__file__).with_name('hybrid_sqd.py')))
    data=code['read'](a.input)
    model=data['model']
    if code['digest'](model)!=data['fingerprint'] or max(r['n'] for r in model['rows'])>10:
        raise ValueError("model")
    service=QiskitRuntimeService(channel='ibm_quantum_platform',token=token,instance=inst,verify=True)
    target=service.backend(a.backend,instance=inst)
    if target.name!=a.backend or service.active_instance()!=inst: raise ValueError("target")
    props=target.properties()
    circuits=[code["circuit"](row) for row in model['rows']]
    compiled=transpile(circuits,backend=target,optimization_level=2,seed_transpiler=27,num_processes=1)
    report=[]
    counts=[]
    for i,q in enumerate(compiled):
        noisy=NoiseModel()
        reads={}
        used=set()
        for op in q.data:
            wires=tuple(q.find_bit(b).index for b in op.qubits)
            used.update(wires)
            if not target.target.instruction_supported(operation_name=op.operation.name,qargs=wires):
                raise ValueError("unsupported")
            if op.operation.name=='measure':
                err=float(props.readout_error(wires[0]))
                reads[wires[0]]=err
        if len(reads)!=q.num_clbits:raise ValueError("measurement")
        # Drop idle wires only. Preserve every ISA operation and every classical bit.
        if len(used)>28: raise ValueError("width")
        ids={w:j for j,w in enumerate(sorted(used))}
        compact=QuantumCircuit(len(ids),q.num_clbits)
        for op in q.data:
            compact.append(op.operation,[ids[q.find_bit(b).index] for b in op.qubits],
                           [q.find_bit(b).index for b in op.clbits])
        for w,err in reads.items():
            noisy.add_readout_error(ReadoutError([[1-err,err],[err,1-err]]),[ids[w]])
        sim=AerSimulator(method='statevector' if len(used)<=22 else 'matrix_product_state',
                         noise_model=noisy,max_parallel_threads=2)
        simulated=sim.run(compact,shots=a.shots,seed_simulator=27+i).result()
        counts.append(simulated.get_counts())
        report.append(dict(depth=q.depth(),wires=len(used),twoQ=sum(len(o.qubits)==2 for o in q.data),
                           meanReadout=sum(reads.values())/len(reads)))
    return dict(format='aether.sqd.samples.v1',model=data['fingerprint'],source='Aer-readout',
                device=a.backend,calibration=props.last_update_date.isoformat(),shots=a.shots,
                compiled=report,counts=counts,hardwareSubmission=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input')
    p.add_argument('output')
    p.add_argument('--backend',default='ibm_fez',type=lambda v:v if re.fullmatch(r'ibm_[a-z0-9_]+',v) else p.error('backend name'))
    p.add_argument('--shots',type=int,default=8192)
    args=p.parse_args()
    if not 1<=args.shots<=1000000:p.error('shots')
    logging.disable(logging.CRITICAL)
    warnings.filterwarnings("ignore")
    try:
        with contextlib.redirect_stderr(io.StringIO()),contextlib.redirect_stdout(io.StringIO()):
            result=run(args)
        with open(args.output,'x',encoding='utf8') as f:
            json.dump(result,f,allow_nan=False)
        print(json.dumps({k:v for k,v in result.items() if k not in ('counts','model')}))
    except Exception as e:
        import traceback
        print(json.dumps({'status':type(e).__name__,'at':[f.name+str(f.lineno) for f in traceback.extract_tb(e.__traceback__)[-5:]]}))
        sys.exit(1)
