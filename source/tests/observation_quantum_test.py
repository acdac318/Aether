"""Offline checks. Neither IBM credentials nor a service connection are used."""
import json
from importlib.util import find_spec
import math
from pathlib import Path
import runpy
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
MODULE = runpy.run_path(str(ROOT / 'bridge' / 'observation_quantum.py'))
run = MODULE['run']
HBAR = MODULE['HBAR_EV_FS']
QISKIT = find_spec("qiskit") is not None
AER = QISKIT and find_spec("qiskit_aer") is not None


class QuantumObservation(unittest.TestCase):
    @unittest.skipUnless(AER, "Install the quantum extra to run Qiskit Aer")
    def test_complex_dynamics_vs_rabi(self):
        # sigma_y rotates |0> into +|1> at pi/2. Measuring sigma_x also checks phase.
        q = dict(hamiltonianEV=[[0, [0, -1]], [[0, 1], 0]], timesFs=[0, math.pi*HBAR/4, math.pi*HBAR/2],
                 shots=8192, seed=2)
        p = run(q)
        self.assertEqual(p['cost']['totalShots'], 3*8192)
        self.assertFalse(p['hardwareSubmission'])
        self.assertEqual(p['rows'][-1]['counts'], {'1': 8192})
        self.assertAlmostEqual(p['rows'][1]['probabilities'][1], .5, delta=.03)
        self.assertEqual(run(q)['rows'], p['rows'])
        x = run(dict(q, observable=[[0, 1], [1, 0]]))
        self.assertAlmostEqual(x['rows'][1]['referenceValue'], 1.)
        self.assertAlmostEqual(x['rows'][1]['value'], 1.)
        self.assertEqual(x['rows'][1]['standardError'], 0.)
        json.dumps(x, allow_nan=False)

    @unittest.skipUnless(QISKIT, "Install the quantum extra for circuit export")
    def test_three_state_and_export(self):
        import numpy as np
        from qiskit import qpy
        from qiskit.quantum_info import Statevector
        q = dict(mode='export', initial=[[0, .6], .8, 0],
                 hamiltonianEV=[[0, [0, .3], .11], [[0, -.3], .81, .1], [.11, .1, 2]],
                 timesFs=[0, .75, 4], labels=['a', 'b', 'c'])
        with tempfile.TemporaryDirectory() as folder:
            out = run(q, output_dir=folder)
            self.assertEqual(len(out['files']), 4)
            self.assertGreater(out['cost']['totalTwoQ'], 0)
            with (Path(folder)/'observations.qpy').open('rb') as f:
                circuits = qpy.load(f)
            self.assertEqual(len(circuits), 3)
            for i, (circuit, row) in enumerate(zip(circuits, out['rows'])):
                self.assertNotIn('counts', row)
                self.assertEqual(row['reference'][-1], 0.)
                qasm = (Path(folder)/f'observe_{i}.qasm').read_text(encoding='utf8')
                self.assertTrue(qasm.startswith('OPENQASM 3.0;'))
                self.assertIn('measure', qasm)
                checks = [circuit]
                if find_spec("qiskit_qasm3_import") is not None:
                    import qiskit_qasm3_import
                    checks.append(qiskit_qasm3_import.parse(qasm))
                for check in checks:
                    probabilities = Statevector.from_instruction(check.remove_final_measurements(inplace=False)).probabilities()
                    np.testing.assert_allclose(probabilities, row['reference'], atol=1e-10)
            with self.assertRaises(ValueError):
                run(q, output_dir=folder)

    @unittest.skipUnless(AER, "Install the quantum extra to run Qiskit Aer")
    def test_dark_bright_and_encoding(self):
        dark = run(dict(experiment='interference', amplitudes=[[0, 2], [0, -2]]))
        bright = run(dict(experiment='interference', amplitudes=[[0, 2], [0, 2]]))
        self.assertAlmostEqual(dark['rows'][0]['value'], 0.)
        self.assertAlmostEqual(bright['rows'][0]['value'], 16.)
        plain = run(dict(experiment='probability', probabilities=[0, 0, 1], shots=10))
        self.assertEqual(plain['rows'][0]['counts'], {'10': 10})
        self.assertIn('No dynamics', plain['quantumRole'])
        self.assertEqual(plain['rows'][0]['paddingProbability'], 0)

    def test_reject_unsafe_and_invalid_input(self):
        model = dict(hamiltonianEV=[[0, 1], [1, 0]])
        for extra in [dict(initial=[1, 1]), dict(hamiltonianEV=[[0, 1], [1, [0, 1]]]),
                      dict(observable=[[0, 1], [0, 0]]), dict(timesFs=[math.nan]),
                      dict(shots=True), dict(token='example'), dict(mode='export'), dict(seed=-1)]:
            with self.assertRaises(ValueError):
                run(dict(model, **extra))
        with patch.dict(run.__globals__, _service=lambda: self.fail('Provider called')):
            for mode in ('preflight', 'submit', 'collect'):
                with self.assertRaisesRegex(ValueError, 'disabled'):
                    run(dict(model, mode=mode, backend='ibm_offline'))

    @unittest.skipUnless(AER, "Install the quantum extra to run Qiskit Aer")
    def test_product_counts_and_multiplicity(self):
        channels = [dict(name='pair', products=['OH', dict(formula='OH')]),
                    dict(name='other', products=['H', 'HO2'])]
        job = dict(kind='quantumObservation', observe='OH', model=dict(channels=channels, source='fixture'),
                   light=dict(wavelengthsNm=[210., 230., 260.]))
        result = dict(engine='cpu-reduced', modelSource='fixture', observe='OH', channels=['pair', 'other'],
                      rows=[{'nm': nm, 'yield': 2*p, 'channelProbabilities': [p, q], 'survival': 1-p-q}
                            for nm, p, q in [(210., 1., 0.), (230., .5, .25), (260., 0., 0.)]])
        payloads = MODULE['product_circuits'](job, result, shots=512, seed=10)
        self.assertEqual(payloads[1]['probabilities'], [.5, .25, .25])
        self.assertEqual([p['seed'] for p in payloads], [10, 11, 12])
        with patch.dict(run.__globals__, _service=lambda: self.fail('Provider called')):
            report = MODULE['measure_products'](job, result, shots=512, seed=10)
        self.assertEqual(report['cost']['measuredShots'], 1536)
        pair, mixed, survival = report['rows']
        self.assertEqual(pair['productCount'], 1024)
        self.assertEqual(pair['yield'], 2.)
        self.assertEqual(mixed['input'], payloads[1])
        self.assertEqual(mixed['counts'], run(payloads[1])['rows'][0]['counts'])
        self.assertEqual(mixed['exactYield'], 1.)
        self.assertAlmostEqual(mixed['modelStandardError'], 1/math.sqrt(512))
        p = mixed['channelCounts'][0]/512
        self.assertAlmostEqual(mixed['yield'], 2*p)
        self.assertAlmostEqual(mixed['standardError'], 2*math.sqrt(p*(1-p)/511))
        self.assertEqual(survival['survivalCount'], 512)
        self.assertEqual(survival['yield'], 0.)
        json.dumps(report, allow_nan=False)
        with self.assertRaises(ValueError):
            MODULE['product_circuits'](job, dict(result, channels=['other', 'pair']))
        result['rows'][1]['survival'] = 0.
        with self.assertRaises(ValueError):
            MODULE['measure_products'](job, result)

    @unittest.skipUnless(QISKIT, "Install the quantum extra for the local backend fixture")
    def test_offline_provider(self):
        # All service operations are local fakes, including a simulated disconnect.
        from qiskit.providers.fake_provider import GenericBackendV2
        backend = GenericBackendV2(num_qubits=3, seed=12)
        backend.name = 'ibm_offline'
        backend.configuration = lambda: SimpleNamespace(simulator=False)
        backend.status = lambda: SimpleNamespace(operational=True)
        instance = 'crn:test-only'
        plan = dict(crn=instance, plan='open')
        usage = dict(usage_remaining_seconds=80, usage_limit_reached=False)
        calls = []
        job = SimpleNamespace(backend=lambda: backend, job_id=lambda: 'offline-job',
                              status=lambda: 'DONE', metrics=lambda: {'usage': {'qpu_charge_time_seconds': .5}},
                              result=lambda: [SimpleNamespace(data=SimpleNamespace(
                                  c=SimpleNamespace(get_counts=lambda: {'10': 12})))])
        service = SimpleNamespace(backend=lambda *a, **k: backend, active_instance=lambda: instance,
                                  instances=lambda: [plan], usage=lambda: usage,
                                  job=lambda identifier: job, jobs=lambda **kw: [job])

        class Sampler:
            def __init__(self, mode, options):
                job.tags = options['environment']['job_tags']

            def run(self, compiled, shots):
                calls.append(shots)
                if len(calls) > 1:
                    raise RuntimeError('mock credential must not appear')
                return job

        model = dict(experiment='probability', probabilities=[0, 0, 1], shots=12, backend=backend.name)
        with (tempfile.TemporaryDirectory() as folder,
              patch.dict(run.__globals__, _service=lambda: (service, instance)),
              patch.dict(sys.modules, qiskit_ibm_runtime=SimpleNamespace(SamplerV2=Sampler))):
            def op(mode, **consent):
                return run(dict(model, mode=mode), ledger_dir=folder, allow_network=True, **consent)
            plan['plan'] = 'other'
            with self.assertRaises(ValueError):
                op('preflight')
            plan['plan'] = 'open'
            usage['usage_remaining_seconds'] = 1
            with self.assertRaises(ValueError):
                op('preflight')
            usage['usage_remaining_seconds'] = 80
            approval = op('preflight')['approval']
            auth = dict(confirm_fingerprint=approval, confirm_shots=12, confirm_free=True)
            with self.assertRaises(ValueError):
                op('submit', **dict(auth, confirm_shots=40))
            with self.assertRaises(ValueError):
                op('submit', **dict(auth, confirm_free=False))
            self.assertEqual(calls, [])
            self.assertEqual(op('submit', **auth)['status'], 'SUBMITTED')
            with self.assertRaises(ValueError):
                op('submit', **auth)
            self.assertEqual(calls, [12])
            self.assertEqual(op('collect')['rows'][0]['counts'], {'10': 12})
            model['probabilities'] = [0, 1, 0]
            auth['confirm_fingerprint'] = op('preflight')['approval']
            with self.assertRaises(ValueError) as error:
                op('submit', **auth)
            self.assertNotIn('mock credential', str(error.exception))
            self.assertIsNone(error.exception.__context__)
            with self.assertRaises(ValueError):
                op('submit', **auth)
            self.assertEqual(op('collect')['jobId'], 'offline-job')
            self.assertEqual(calls, [12, 12])
            for path in Path(folder).iterdir():
                self.assertNotIn(instance, path.read_text(encoding='utf8'))


if __name__ == '__main__':
    unittest.main()
