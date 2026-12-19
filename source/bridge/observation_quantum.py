"""Small closed-system quantum observations, with an independent CPU control.

Network operations require a separate Python opt-in. No provider credentials or
storage paths are accepted in the JSON document.
"""
import contextlib
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import time

HBAR_EV_FS = 0.6582119569509067
_REMOTE = ('preflight', 'submit', 'collect')
_BASIS = ['rz', 'sx', 'x', 'cx']
_ROLES = {
    'evolution': ('Prepare the initial state, change basis, apply time-dependent phases, '
                  'recombine amplitudes and measure.',
                  'Diagonalize H and the optional observable, synthesize gates, '
                  'compare with direct matrix exponential propagation.'),
    'interference': ('Prepare signed complex amplitudes, apply Hadamards and measure interference.',
                     'Normalize amplitudes, recover the squared coherent sum and compare with direct summation.'),
    'probability': ('Prepare and sample supplied probabilities. No dynamics or yield prediction.',
                    'Supply the full distribution and take square roots to prepare the state.'),
}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x):
    _check(type(x) in (float, int) and abs(x) <= 1e100 and math.isfinite(x),
           'Expected a finite real number.')
    return float(x)


def _complex(x):
    if isinstance(x, list) and len(x) == 2:
        return complex(_number(x[0]), _number(x[1]))
    return complex(_number(x))


def _digest(obj):
    data = json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def _validate(payload):
    import numpy as np
    _check(isinstance(payload, dict), 'Expected a JSON object.')
    kind = payload.get('experiment', 'evolution')
    mode = payload.get('mode', 'local')
    _check(isinstance(kind, str) and kind in _ROLES, 'Unknown observation experiment.')
    _check(mode in ('local', 'export', *_REMOTE), 'Unknown observation mode.')
    keys = {'experiment', 'mode', 'seed', 'shots', 'labels'}
    if mode in _REMOTE:
        keys.update(('backend', 'maxSeconds'))
        _check(isinstance(payload.get('backend'), str) and
               re.fullmatch(r'ibm_[a-z0-9_]{1,60}', payload['backend']), 'An explicit IBM backend is required.')
        sec = payload.get('maxSeconds', 60)
        _check(type(sec) is int and 1 <= sec <= 300, 'Choose a maximum of 1–300 QPU seconds.')
    field = dict(evolution='hamiltonianEV', interference='amplitudes', probability='probabilities')[kind]
    keys.add(field)
    if kind == 'evolution':
        keys.update(('initial', 'timesFs', 'observable'))
    _check(set(payload) <= keys, 'Unexpected input. Credentials and paths are not request fields.')
    v = payload.get(field)
    _check(isinstance(v, list) and 2 <= len(v) <= 32, 'Use 2–32 states for dense circuit synthesis.')
    n = len(v)
    labels = payload.get('labels', [str(i) for i in range(n)])
    _check(isinstance(labels, list) and len(labels) == n and
           all(isinstance(s, str) and 0 < len(s) <= 96 and s.isprintable() for s in labels)
           and len(set(labels)) == n, 'Use one distinct, short label per state.')
    times = payload.get('timesFs', [0])
    _check(isinstance(times, list) and 1 <= len(times) <= 128 and len(times)*n*n <= 32768,
           'Split into smaller time batches for dense synthesis.')
    times = [_number(x) for x in times]
    shots, seed = payload.get('shots', 4096), payload.get('seed', 27)
    _check(type(shots) is int and shots > 0 and shots * len(times) <= 2_000_000, 'Invalid shot budget.')
    _check(type(seed) is int and 0 <= seed < 2**32, 'Invalid random seed.')

    def hermitian(a):
        _check(isinstance(a, list) and len(a) == n and all(isinstance(r, list) and len(r) == n for r in a),
               'Expected a square matrix with one row per state.')
        matrix = np.array([[_complex(x) for x in r] for r in a])
        _check(np.allclose(matrix, matrix.conj().T, atol=1e-12, rtol=0), 'A Hermitian operator is required.')
        return (matrix + matrix.conj().T) / 2

    model = dict(n=n, width=(n-1).bit_length(), times=times, labels=labels, shots=shots,
                 seed=seed, kind=kind, mode=mode)
    if kind == 'probability':
        p = np.array([_number(x) for x in v])
        _check(min(p) >= 0 and abs(p.sum()-1) < 1e-10, 'Probabilities must be nonnegative and sum to one.')
        model['state'] = np.sqrt(p/p.sum())
    else:
        if kind == 'evolution':
            model['H'] = hermitian(v)
            _check(np.max(abs(model['H'])) * max(map(abs, times)) * n <= 1e7,
                   'Phase range too large. Remove a common energy offset or shorten the time interval.')
            v = payload.get('initial', [1] + [0]*(n-1))
            if 'observable' in payload:
                model['observable'] = hermitian(payload['observable'])
        _check(isinstance(v, list) and len(v) == n, 'One amplitude per basis state is required.')
        z = np.array([_complex(x) for x in v])
        norm = float(np.linalg.norm(z))
        _check(norm > 0 and (kind == 'interference' or abs(norm-1) < 1e-10),
               'Use a nonzero vector and a normalized initial state.')
        model['state'] = z/norm
        if kind == 'interference':
            _check(1e-70 <= norm <= 1e70, 'Rescale the amplitude vector first.')
            model.update(scale=(2**model['width'])*norm**2, direct=float(abs(z.sum())**2))
    # Operational fields and caption edits must not change the duplicate guard.
    def array(a):
        return np.stack((a.real, a.imag), axis=-1).tolist()
    fingerprint = dict(experiment=kind, times=times, shots=shots, state=array(model['state']),
                       backend=payload.get('backend'))
    for key in ('H', 'observable'):
        if key in model:
            fingerprint[key] = array(model[key])
    model['fingerprint'] = _digest(fingerprint)
    return model


def _build(model):
    import numpy as np
    from scipy.linalg import expm
    from qiskit import QuantumCircuit, transpile
    from qiskit.circuit.library import DiagonalGate, StatePreparation
    from qiskit.quantum_info import Statevector

    n, w, psi = model['n'], model['width'], model['state']
    size = 2**w
    kind = model['kind']
    bare = QuantumCircuit(w)
    bare.append(StatePreparation(np.pad(psi, (0, size-n))), range(w))
    # Gates act as the identity on the padding subspace, even for complex H.
    def basis(circuit, matrix):
        a = np.eye(size, dtype=complex)
        a[:n, :n] = matrix
        circuit.unitary(a, range(w))

    if kind == 'evolution':
        h = model['H']
        energies, orbitals = np.linalg.eigh(h)
        basis(bare, orbitals.conj().T)
        if 'observable' in model:
            values, vectors = np.linalg.eigh(model['observable'])
            model['values'] = np.pad(values, (0, size-n)).tolist()
    elif kind == 'interference':
        model['values'] = [model['scale']] + [0.]*(size-1)
        bare.h(range(w))
    rows, logical = [], []
    for i, t in enumerate(model['times']):
        circuit = bare.copy(name=f'observe_{i}')
        row = dict(timeFs=t if kind == 'evolution' else None)
        if kind == 'evolution':
            phase = np.exp((-1j*t/HBAR_EV_FS)*energies)
            circuit.append(DiagonalGate(np.pad(phase, (0, size-n), constant_values=1)), range(w))
            basis(circuit, orbitals)
            propagated = expm((-1j*t/HBAR_EV_FS)*h) @ psi
            if 'observable' in model:
                basis(circuit, vectors.conj().T)
                row['referenceValue'] = float(np.vdot(propagated, model['observable'] @ propagated).real)
                propagated = vectors.conj().T @ propagated
            p = abs(np.pad(propagated, (0, size-n)))**2
        elif kind == 'interference':
            # Walsh transform on zero-padded input, independent of the gate simulator.
            p = np.array([abs(sum((-1)**((j & k).bit_count()) * z for j, z in enumerate(psi)))**2/size
                          for k in range(size)])
            row['referenceValue'] = model['direct']
        else:
            p = np.pad(abs(psi)**2, (0, size-n))
        row['reference'] = p.tolist()
        measured = QuantumCircuit(w, w, name=circuit.name)
        measured.compose(circuit, inplace=True)
        measured.measure(range(w), range(w))
        logical.append(measured)
        rows.append(row)
    circuits = transpile(logical, basis_gates=_BASIS, optimization_level=1,
                         seed_transpiler=model['seed'], num_processes=1)
    for row, circuit in zip(rows, circuits, strict=True):
        ideal = Statevector.from_instruction(circuit.remove_final_measurements(inplace=False)).probabilities()
        delta = float(np.max(abs(ideal-row['reference'])))
        _check(delta < 1e-8, 'Circuit failed the independent CPU control.')
        row.update(depth=circuit.depth(), twoQ=circuit.count_ops().get('cx', 0), ideal=ideal.tolist(),
                   maxControlError=delta)
    return rows, circuits


def _measure(report, counts):
    import numpy as np
    rows, w = report['rows'], report['qubits']
    _check(len(counts) == len(rows), 'Unexpected number of measurement records.')
    for row, record in zip(rows, counts, strict=True):
        _check(isinstance(record, dict) and all(isinstance(k, str) and re.fullmatch('[01]{%d}' % w, k)
               and type(v) is int and v >= 0 for k, v in record.items()), 'Invalid readout.')
        n = sum(record.values())
        _check(n == report['cost']['shotsPerCircuit'], 'Missing or excess shots.')
        p = np.array([record.get(format(i, f'0{w}b'), 0)/n for i in range(2**w)])
        row.update(probabilities=p.tolist(), counts=record, shots=n,
                   paddingProbability=float(p[report['physicalOutcomes']:].sum()),
                   totalVariation=float(np.sum(abs(p-row['reference']))/2))
        if 'outcomeValues' in report:
            values = np.asarray(report['outcomeValues'])
            average = float(p @ values)
            row.update(value=average, standardError=math.sqrt(float(p @ (values-average)**2)/(n-1)) if n > 1 else None)
    return report


def _export(circuits, directory):
    from qiskit import qpy, qasm3
    target = Path(directory)
    target.mkdir(parents=True, exist_ok=True)
    records = []
    data = io.BytesIO()
    qpy.dump(circuits, data)
    files = [('observations.qpy', data.getvalue())]
    files.extend((f'{c.name}.qasm', qasm3.dumps(c).encode()) for c in circuits)
    _check(not any((target / name).exists() for name, _ in files), 'Choose a new export directory.')
    for name, blob in files:
        with (target / name).open('xb') as f:
            f.write(blob)
        records.append(dict(name=name, sha256=hashlib.sha256(blob).hexdigest(), bytes=len(blob)))
    return records


def _service():
    # Environment only. Never invoke the saved-account or credential-writing API.
    token = os.environ.get('AETHER_IBM_TOKEN')
    instance = os.environ.get('AETHER_IBM_OPEN_CRN')
    _check(token and instance and instance.startswith('crn:'), 'IBM account unavailable.')
    from qiskit_ibm_runtime import QiskitRuntimeService
    return (QiskitRuntimeService(channel='ibm_quantum_platform', token=token,
                                 instance=instance, verify=True, plans_preference=['open']), instance)


def _quota(service, instance, maximum):
    plans = [i.get('plan') for i in service.instances() if i.get('crn') == instance]
    _check(plans == ['open'] and service.active_instance() == instance, 'Unknown free instance.')
    usage = service.usage()
    available = _number(usage.get('usage_remaining_seconds'))
    _check(usage.get('usage_limit_reached') is False and available >= maximum and
           service.active_instance() == instance, 'Insufficient confirmed quota.')
    return available


def _save(path, data):
    with path.open('x', encoding='utf8') as stream:
        json.dump(data, stream, allow_nan=False)
        stream.flush()
        os.fsync(stream.fileno())


def _check_isa(circuit, row, backend):
    """Simulate only the active wires, restoring the final classical-bit mapping."""
    import numpy as np
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Statevector
    used = sorted({circuit.find_bit(q).index for op in circuit.data for q in op.qubits})
    _check(0 < len(used) <= 16, 'ISA audit exceeds local statevector budget.')
    compact = QuantumCircuit(len(used))
    mapping = {}
    gates = []
    for op in circuit.data:
        wires = tuple(circuit.find_bit(q).index for q in op.qubits)
        name = op.operation.name
        _check(backend.target.instruction_supported(operation_name=name, qargs=wires), 'Unsupported ISA.')
        gates.append([name, wires, [float(x) for x in op.operation.params]])
        if name == 'measure':
            bit = circuit.find_bit(op.clbits[0]).index
            _check(bit not in mapping, 'Duplicate measurement.')
            mapping[bit] = used.index(wires[0])
        else:
            _check(all(used.index(q) not in mapping.values() for q in wires), 'Gate after measurement.')
            compact.append(op.operation, [used.index(q) for q in wires])
    _check(len(set(mapping.values())) == circuit.num_clbits, 'Missing measurement.')
    order = [mapping[i] for i in range(circuit.num_clbits)]
    p = Statevector.from_instruction(compact).probabilities(qargs=order)
    err = float(np.max(abs(p-row['reference'])))
    _check(err < 1e-8, 'ISA state failed CPU control.')
    row.update(isaDepth=circuit.depth(), isaTwoQ=sum(len(x[1]) == 2 for x in gates), isaError=err)
    return _digest([gates, order])


def _remote(payload, model, report, circuits, ledger, approval, shots, free):
    from qiskit import transpile
    name, mode = payload['backend'], model['mode']
    maximum = payload.get('maxSeconds', 60)
    if mode == 'submit':
        _check(free is True and type(shots) is int and shots == report['cost']['totalShots']
               and isinstance(approval, str) and re.fullmatch('[a-f0-9]{64}', approval), 'Approval required.')
    key = model['fingerprint']
    tag = 'aether-observe-' + key[:32]
    if mode != 'preflight':
        _check(ledger is not None, 'A stable local ledger is required.')
        ledger = Path(ledger)
        pending, known = ledger/(key+'.attempt'), ledger/(key+'.job')
        if mode == 'submit':
            _check(not (pending.exists() or known.exists()), 'Attempt already recorded.')
        else:
            _check(pending.exists(), 'No local submission attempt.')
    service, instance = _service()
    report.update(backend=name)
    if mode == 'collect':
        record = json.loads(pending.read_text(encoding='utf8'))
        _check(record['tag'] == tag and record['backend'] == name and service.active_instance() == instance
               and record['instanceHash'] == _digest(instance),
               'Wrong instance or record.')
        if known.exists():
            job = service.job(json.loads(known.read_text(encoding='utf8'))['jobId'])
        else:
            # Covers a crash or connection loss after acceptance. Never resubmit.
            matches = service.jobs(job_tags=[tag], limit=2)
            _check(len(matches) == 1, 'No unique recovery match.')
            job = matches[0]
        job_id = job.job_id()
        _check(re.fullmatch('[a-zA-Z0-9_-]{1,128}', job_id) and tag in job.tags and
               job.backend().name == name and service.active_instance() == instance, 'Identity mismatch.')
        if not known.exists():
            _save(known, dict(jobId=job_id))
        _check(job_id == json.loads(known.read_text(encoding='utf8'))['jobId'], 'Inconsistent job.')
        status = job.status()
        status = getattr(status, 'name', str(status))
        _check(status in ('INITIALIZING', 'VALIDATING', 'QUEUED', 'RUNNING', 'DONE', 'ERROR', 'CANCELLED'),
               'Unknown job status.')
        report.update(jobId=job_id, status=status, engine='IBM SamplerV2', hardwareSubmission=True)
        report['cost']['maxQpuSeconds'] = record['maxSeconds']
        for row, isa in zip(report['rows'], record['isa'], strict=True):
            row.update({k: _number(isa[k]) for k in ('isaDepth', 'isaTwoQ', 'isaError')})
        if status == 'DONE':
            results = job.result()
            counts = [result.data.c.get_counts() for result in results]
            usage = job.metrics().get('usage', {})
            actual = usage.get('qpu_charge_time_seconds')
            report['cost']['reportedQpuSeconds'] = _number(actual) if actual is not None else None
            _check(service.active_instance() == instance, 'Instance changed.')
            _measure(report, counts)
        return report
    available = _quota(service, instance, maximum)
    backend = service.backend(name, instance=instance)
    _check(backend.name == name and backend.configuration().simulator is False and
           backend.status().operational and service.active_instance() == instance, 'Backend unavailable.')
    compiled = transpile(circuits, backend=backend, seed_transpiler=model['seed'],
                         optimization_level=1, num_processes=1)
    records = [_check_isa(c, row, backend) for c, row in zip(compiled, report['rows'], strict=True)]
    proof = _digest([key, records, maximum, instance])
    report.update(engine='IBM ISA audit', status='PREFLIGHT', approval=proof)
    report['cost'].update(maxQpuSeconds=maximum, freeSecondsAtCheck=available)
    if mode == 'preflight':
        return report
    _check(proof == approval, 'Preflight changed.')
    from qiskit_ibm_runtime import SamplerV2
    sampler = SamplerV2(mode=backend, options={'max_execution_time': maximum,
                        'environment': {'job_tags': [tag]},
                        'twirling': {'enable_gates': False, 'enable_measure': False}})
    ledger.mkdir(mode=0o700, parents=True, exist_ok=True)
    _quota(service, instance, maximum)
    _save(pending, dict(backend=name, tag=tag, approval=proof, instanceHash=_digest(instance), maxSeconds=maximum,
                        isa=[{k: row[k] for k in ('isaDepth', 'isaTwoQ', 'isaError')} for row in report['rows']]))
    job = sampler.run(compiled, shots=model['shots'])
    job_id = job.job_id()
    _check(re.fullmatch('[a-zA-Z0-9_-]{1,128}', job_id), 'Unrecognized job identifier.')
    _save(known, dict(jobId=job_id))
    report.update(engine='IBM SamplerV2', hardwareSubmission=True, status='SUBMITTED', jobId=job_id)
    return report


def run(payload, *, output_dir=None, ledger_dir=None, allow_network=False,
        confirm_fingerprint=None, confirm_shots=None, confirm_free=False):
    """Run on a local Aer simulator by default. See docs/observation-quantum.md."""
    start = time.perf_counter()
    model = _validate(payload)
    kind, mode = model['kind'], model['mode']
    if mode in _REMOTE:
        _check(allow_network is True, 'IBM access is disabled. Local execution needs no credentials.')
    if mode == 'export':
        _check(output_dir is not None, 'Choose an empty export directory.')
    rows, circuits = _build(model)
    cost = dict(circuits=len(rows), shotsPerCircuit=model['shots'], totalShots=model['shots']*len(rows),
                totalTwoQ=sum(row['twoQ'] for row in rows), reportedQpuSeconds=None,
                preparationSeconds=time.perf_counter()-start)
    out = dict(format='aether.observation-quantum.v1', experiment=kind, mode=mode,
               fingerprint=model['fingerprint'], qubits=model['width'], seed=model['seed'],
               physicalOutcomes=2**model['width'] if kind == 'interference' else model['n'],
               inputLabels=model['labels'], quantumRole=_ROLES[kind][0], classicalRole=_ROLES[kind][1],
               hardwareSubmission=False, rows=rows, cost=cost,
               measurement='observableEigenbasis' if 'observable' in model else
                           'Walsh' if kind == 'interference' else 'computational')
    if 'values' in model:
        out['outcomeValues'] = model['values']
    if output_dir is not None:
        out['files'] = _export(circuits, output_dir)
    if mode == 'local':
        from qiskit_aer import AerSimulator
        sim = AerSimulator(method='statevector', max_parallel_threads=1)
        simulation_start = time.perf_counter()
        result = sim.run(circuits, shots=model['shots'], seed_simulator=model['seed']).result()
        cost['samplingSeconds'] = time.perf_counter() - simulation_start
        _check(result.success, 'Local simulator failed.')
        out.update(engine='Qiskit Aer', status='DONE')
        _measure(out, [result.get_counts(i) for i in range(len(rows))])
    elif mode == 'export':
        out.update(engine='Qiskit', status='EXPORTED')
    else:
        # Never pass provider messages, account identifiers or token-bearing URLs to callers.
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            try:
                _remote(payload, model, out, circuits, ledger_dir,
                        confirm_fingerprint, confirm_shots, confirm_free)
            except Exception:
                failure = True
            else:
                failure = False
        if failure:
            raise ValueError('IBM '+mode+' could not be verified. Check the Open plan, quota, '
                             'backend, approval and local ledger. Use collect after an uncertain submission.')
    if all('isaTwoQ' in row for row in rows):
        cost['isaTotalTwoQ'] = sum(row['isaTwoQ'] for row in rows)
    cost['measuredShots'] = sum(row.get('shots', 0) for row in rows)
    cost['wallSeconds'] = time.perf_counter()-start
    return out


def _product_plan(job, result, shots, seed):
    _check(isinstance(job, dict) and isinstance(result, dict) and
           job.get('kind') == 'quantumObservation' and result.get('engine') == 'cpu-reduced',
           'Supply a reduced observation job and its CPU result.')
    _check(type(seed) is int and 0 <= seed < 2**32 and type(shots) is int and 1 <= shots <= 2_000_000,
           'Invalid shot budget or random seed.')
    model, light = job.get('model'), job.get('light')
    _check(isinstance(model, dict) and isinstance(light, dict), 'Missing observation model or light.')
    channels, wavelengths, rows = model.get('channels'), light.get('wavelengthsNm'), result.get('rows')
    target = job.get('observe')
    _check(isinstance(target, str) and target and target == result.get('observe') and
           model.get('source') == result.get('modelSource'), 'Observation model or product mismatch.')
    _check(isinstance(channels, list) and 1 <= len(channels) <= 31 and
           all(isinstance(c, dict) and isinstance(c.get('name'), str) and c['name'].strip() and
               isinstance(c.get('products'), list) and c['products'] for c in channels),
           'Use 1–31 competing channels with named products.')
    names = [c['name'] for c in channels]
    _check(len(set(names)) == len(names) and names == result.get('channels'), 'Channel order mismatch.')
    weights = []
    for channel in channels:
        products = [p.get('formula') if isinstance(p, dict) else p for p in channel['products']]
        _check(all(isinstance(p, str) and p for p in products), 'Missing product formula.')
        weights.append(products.count(target))
    _check(any(weights), 'Product absent from all channels.')
    weights.append(0)  # survival gives no product before the end of the observation
    _check(isinstance(rows, list) and rows and isinstance(wavelengths, list) and
           len(rows) == len(wavelengths), 'Missing wavelength records.')
    inputs = []
    for i, (row, wavelength) in enumerate(zip(rows, wavelengths)):
        _check(isinstance(row, dict) and _number(row.get('nm')) == _number(wavelength) > 0,
               'Wavelength order mismatch.')
        probs = row.get('channelProbabilities')
        _check(isinstance(probs, list) and len(probs) == len(channels), 'Wrong channel probability count.')
        p = [_number(v) for v in probs] + [_number(row.get('survival'))]
        total = math.fsum(p)
        _check(min(p) >= 0 and abs(total-1) <= 1e-8, 'Probability balance failed.')
        exact = math.fsum(w*x for w, x in zip(weights, p))
        _check(math.isclose(exact, _number(row.get('yield')), rel_tol=1e-9, abs_tol=1e-10),
               'CPU yield disagrees with product multiplicities.')
        inputs.append(dict(experiment='probability', mode='local', shots=shots, seed=(seed+i) % 2**32,
                           labels=[f'channel {j}' for j in range(len(names))] + ['survival'],
                           probabilities=[x/total for x in p]))
    return inputs, weights


def product_circuits(job, result, *, shots=4096, seed=27):
    """Return one local probability-encoding input per reduced-model wavelength."""
    return _product_plan(job, result, shots, seed)[0]


def measure_products(job, result, *, shots=4096, seed=27):
    """Locally sample reaction channels and count products per absorbed photon.

    A shot is one categorical draw. A branch may produce several copies of
    the observed formula. Survival is a distinct possible outcome retained
    in the denominator even when the observation window is short.
    """
    start = time.perf_counter()
    inputs, weights = _product_plan(job, result, shots, seed)
    rows = []
    for source, payload in zip(result['rows'], inputs):
        measurement = run(payload)
        record = measurement['rows'][0]
        counts = record['counts']
        n = len(weights)
        _check(record['paddingProbability'] == 0., 'Unexpected population outside the channel register.')
        samples = [counts.get(format(i, f"0{measurement['qubits']}b"), 0) for i in range(n)]
        product_count = sum(k*w for k, w in zip(samples, weights))
        estimate = product_count/shots
        exact = math.fsum(p*w for p, w in zip(payload['probabilities'], weights))
        sum_sq = sum(k*(w-estimate)**2 for k, w in zip(samples, weights))
        variance = math.fsum(p*(w-exact)**2 for p, w in zip(payload['probabilities'], weights))
        rows.append(dict(record, nm=source['nm'], seed=payload['seed'], input=payload,
                         fingerprint=measurement['fingerprint'], channelCounts=samples[:-1],
                         survivalCount=samples[-1], productCount=product_count, exactYield=exact,
                         cpuYield=source['yield'], standardError=math.sqrt(sum_sq/(shots*(shots-1))) if shots > 1 else None,
                         modelStandardError=math.sqrt(variance/shots), **{'yield': estimate}))
    return dict(format='aether.observation-products.v1', experiment='probability', engine='Qiskit Aer',
                mode='local', hardwareSubmission=False, observe=job['observe'],
                channels=result['channels'], multiplicities=weights[:-1], qubits=(len(weights)-1).bit_length(),
                unit=job['observe']+'/absorbed photon', rows=rows,
                quantumRole='Encode the supplied channel and survival probabilities, then sample the register.',
                classicalRole='Predict chemical probabilities, map each measured outcome to product multiplicity and compute yield.',
                warnings=[*result.get('warnings', []), 'Simulation shots quantify sampling uncertainty only. '
                          'The reduced CPU model supplied every probability. No new chemistry or hardware measurement.'],
                cost=dict(circuits=len(rows), shotsPerCircuit=shots, totalShots=len(rows)*shots,
                          measuredShots=sum(r['shots'] for r in rows), totalTwoQ=sum(r['twoQ'] for r in rows),
                          wallSeconds=time.perf_counter()-start))
