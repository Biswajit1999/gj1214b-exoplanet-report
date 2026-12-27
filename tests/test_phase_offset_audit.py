"""Validate the GJ 1214 b phase-offset diagnostic."""

import unittest

import numpy as np

import phase_offset_audit as audit


class PhaseOffsetTests(unittest.TestCase):
    def test_gls_and_common_shift(self):
        x = np.linspace(-1, 1, 14)
        sigmas = np.linspace(2, 5, 14)
        d = np.column_stack((np.ones(len(x)), x))
        y = -42 + 15 * x
        cov = audit.covariance(sigmas, .7, 5)
        beta, _, stat = audit.fit(y, d, cov)
        np.testing.assert_allclose(beta, [-42, 15], atol=1e-12)
        self.assertLess(stat, 1e-24)
        self.assertAlmostEqual(audit.p_value(y, cov), audit.p_value(y + 18, cov))
        self.assertTrue(np.all(np.linalg.eigvalsh(audit.covariance(sigmas, -.25, 0)) > 0))

    def test_archive_reference_and_max_t_seed(self):
        result, scenarios, loo, pairs, data = audit.calculate()
        self.assertEqual(len(scenarios), 124)
        self.assertEqual(len(loo), 14)
        self.assertEqual(len(pairs), 91)
        self.assertEqual(result["pair_intervals_excluding_zero"], 19)
        self.assertAlmostEqual(result["primary"]["constant_chi2"], 109.608138, places=5)
        self.assertAlmostEqual(result["primary"]["constant_p05_crossing_deg"], 10.142348, places=5)
        self.assertTrue(np.all(data[2] < 0))
        self.assertTrue(all(0 < row["max_t_adjusted_p_mc"] <= 1 for row in pairs))
