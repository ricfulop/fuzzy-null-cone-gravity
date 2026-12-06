import json
import unittest

import numpy as np

import lorentzian as testbed


class LorentzianTests(unittest.TestCase):
    def test_weyl_and_action_signature(self):
        blocks = testbed.weyl()
        complementary = blocks * testbed.METRIC[:, None, None]
        np.testing.assert_array_equal(blocks, blocks.transpose(0, 2, 1))
        for mu, block in enumerate(blocks):
            for nu, other in enumerate(blocks):
                rhs = 2 * testbed.METRIC[mu] * np.eye(16) if mu == nu else 0
                np.testing.assert_array_equal(block @ complementary[nu] + other @ complementary[mu], rhs)

        matrices = np.zeros((10, 4, 4), dtype=complex)
        matrices[1, :2, :2] = [[0, 1], [1, 0]]
        matrices[2, :2, :2] = [[1, 0], [0, -1]]
        self.assertEqual(testbed.bosonic_action(matrices), 4.0)
        matrices[[0, 2]] = matrices[[2, 0]]
        self.assertEqual(testbed.bosonic_action(matrices), -4.0)

    def test_pivoted_signed_pfaffian_and_zero(self):
        upper = np.array([[0., 1., 5., 2.], [0., 0., 3., 6.],
                          [0., 0., 0., 4.], [0., 0., 0., 0.]])
        matrix = upper - upper.T
        sign, logabs = testbed.pf_skew(matrix)
        self.assertEqual(sign, -1)
        self.assertAlmostEqual(sign * np.exp(logabs), 1 * 4 - 5 * 6 + 2 * 3)
        order = [1, 0, 2, 3]
        self.assertEqual(testbed.pf_skew(matrix[np.ix_(order, order)])[0], 1)
        self.assertEqual(testbed.pf_skew(np.zeros((4, 4))), (0, -np.inf))

    def test_pauli_gap_and_temporal_window_boundary(self):
        spatial = np.zeros((9, 5, 5), dtype=complex)
        spatial[0, :2, :2] = [[0, 1], [1, 0]]
        spatial[1, :2, :2] = [[0, -1j], [1j, 0]]
        spatial[2, :2, :2] = [[1, 0], [0, -1]]
        quadrupole, (gap, tail) = testbed.spatial_observables(spatial)
        self.assertAlmostEqual(np.trace(quadrupole), 0)
        self.assertAlmostEqual(gap, 1 / 3)
        self.assertEqual(tail, 0)
        with self.assertRaises(FloatingPointError):
            testbed.spectral_windows(np.diag([-1., 0., 0., 1.]))

    def test_connected_estimator_keeps_negative_and_complex_weights(self):
        weights = np.array([1, -2j, 1 + 1j])
        early = np.array([1, 3, -2])
        late = np.array([3, 1, 4])
        traceless = np.diag([1, -1] + [0] * 7) / np.sqrt(2)
        quadrupoles = np.stack((early, late), axis=1)[..., None, None] * traceless
        result = testbed.summarize(weights, quadrupoles, np.zeros((3, 5)), 0.0)
        normalized = weights / weights.sum()
        expected = normalized @ (early * late) - (normalized @ early) * (normalized @ late)
        self.assertAlmostEqual(result["connected_quadrupole"]["real"], expected.real)
        self.assertAlmostEqual(result["connected_quadrupole"]["imag"], expected.imag)
        self.assertGreater(result["connected_quadrupole_stderr"]["imag"], 0)
        zero_denom = testbed.summarize(np.array([1, -1, 0]), quadrupoles, np.zeros((3, 5)), 0.0)
        self.assertEqual(zero_denom["weight_snr"], 0)
        self.assertIsNone(zero_denom["connected_quadrupole"])

    def test_quick_run_schema_and_controls(self):
        result = testbed.run(quick=True)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["sizes"], [4, 5])
        self.assertTrue(result["signed_pfaffian"])
        self.assertTrue(result["bosonic_control"])
        self.assertTrue(result["two_regulators"])
        self.assertLess(result["max_control_residual"], 1e-10)
        self.assertEqual(len(result["rows"]), 4)
        snrs = []
        for row in result["rows"]:
            self.assertEqual(sum(row["pfaffian_sign_counts"].values()), 4)
            for arm in ("fermionic", "bosonic"):
                snrs.append(row[arm]["weight_snr"])
                self.assertIsNotNone(row[arm]["connected_quadrupole"])
        self.assertEqual(result["min_weight_snr"], min(snrs))

    def test_sampling_trace_bounds(self):
        rng = np.random.default_rng(1)
        for n in testbed.SIZES:
            model = testbed.Model(n)
            for regulator in testbed.REGULATORS:
                matrices = model.matrices(testbed.sample(rng, n, regulator))
                np.testing.assert_allclose(matrices.conj().transpose(0, 2, 1), matrices)
                np.testing.assert_allclose(np.trace(matrices, axis1=1, axis2=2), 0, atol=1e-14)
                self.assertLess(np.sum(abs(matrices[0]) ** 2) / n, regulator[0])
                self.assertLess(np.sum(abs(matrices[1:]) ** 2) / n, regulator[1])


if __name__ == "__main__":
    unittest.main()
