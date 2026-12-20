"""Inject a single large residual in the final unshifted PySCF check."""
from pathlib import Path
import runpy
import unittest

from pyscf import gto, scf

solve = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'bridge/aether_scf.py'))['solve']


class VerificationRetry(unittest.TestCase):
    def run_rhf(self, budget, fail_twice=False):
        mol = gto.M(atom='H 0 0 0; H 0 0 .74', basis='sto-3g', verbose=0)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.max_cycle = budget
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-8
        real_kernel = mf.kernel
        calls = []

        def observed_kernel(dm0):
            calls.append(dm0)
            check = mf.check_convergence

            def inject(env):
                if env.get('scf_conv', False) and (len(calls) == 1 or fail_twice):
                    env = dict(env, norm_gorb=2e-8)
                return check(env)

            mf.check_convergence = inject
            try:
                return real_kernel(dm0=dm0)
            finally:
                mf.check_convergence = check

        mf.kernel = observed_kernel
        out, history, report = solve(mf, mode='verify', target='reference', cores=1)
        self.assertEqual(out.max_cycle, budget)
        self.assertEqual(out.conv_tol_grad, 1e-8)
        self.assertEqual(out.conv_tol, 1e-12)
        self.assertEqual(report['cycles'], len(history))
        self.assertLessEqual(report['cycles'], budget)
        self.assertEqual(out.converged, report['converged'])
        return calls, report

    def test_retry_uses_the_same_state_and_strict_thresholds(self):
        calls, report = self.run_rhf(30)
        self.assertEqual(len(calls), 2)
        self.assertIsNotNone(calls[1])
        self.assertTrue(report['converged'])
        self.assertGreater(report['verificationRetryOverlap'], .999999)
        checks = [r for r in report['trace'] if r['verification']]
        self.assertEqual(len(checks), 2)
        self.assertGreater(checks[0]['gradient'], report['gradientTolerance'])
        self.assertLess(checks[1]['gradient'], report['gradientTolerance'])
        self.assertLess(abs(checks[1]['changeHa']), report['energyToleranceHa'])
        self.assertAlmostEqual(checks[0]['energyHa'], checks[1]['energyHa'], places=11)

    def test_retry_does_not_exceed_the_budget(self):
        _, complete = self.run_rhf(30)
        budget = next(row['iteration'] for row in complete['trace'] if row['verification'])
        calls, report = self.run_rhf(budget)
        self.assertEqual(len(calls), 1)
        self.assertFalse(report['converged'])
        self.assertNotIn('verificationRetryOverlap', report)

    def test_second_failed_check_remains_a_failure(self):
        calls, report = self.run_rhf(30, fail_twice=True)
        self.assertEqual(len(calls), 2)
        self.assertFalse(report['converged'])
        self.assertIn('unconverged', report['warnings'])
