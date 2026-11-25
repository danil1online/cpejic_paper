"""Unit tests for the frozen problem constants of milestone M1 (sub-step 1.1.1).

Run with: .venv/bin/python -m unittest discover tests
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src import instance


class TestCanonicalNames(unittest.TestCase):
    def test_method_name_ru(self):
        self.assertEqual(
            instance.METHOD_NAME_RU,
            "Причинный параметрический метод экспоненциальной компенсации температурного дрейфа сопротивления обмотки (метод экспоненциального джоулева интегратора, ЭДжИ)",
        )

    def test_method_name_en(self):
        self.assertEqual(
            instance.METHOD_NAME_EN,
            "Causal Parametric Exponential Joule-Integral Compensation (CPEJIC)",
        )

    def test_abbreviations(self):
        self.assertEqual(instance.METHOD_ABBR_EN, "CPEJIC")
        self.assertEqual(instance.METHOD_ABBR_RU, "ЭДжИ")


class TestFrozenConstants(unittest.TestCase):
    def test_toroid_reference_sample(self):
        self.assertEqual(instance.W_TURNS, 196)
        self.assertEqual(instance.R_I_OHM, 10.0)
        self.assertEqual(instance.L_MAX_H, 1.148)
        self.assertEqual(instance.PSI_R_WB, 0.00417)
        self.assertEqual(instance.PSI_M_WB, 0.00794)

    def test_second_scale_electromagnet(self):
        self.assertEqual(instance.W2_TURNS, 950)
        self.assertEqual(instance.R2_I_OHM, 24.5)
        self.assertEqual(instance.CORE_AREA_M2, 127e-6)
        self.assertEqual(instance.CORE_PATH_M, 0.056)
        self.assertEqual(instance.M_CU_KG, 0.027)
        self.assertEqual(instance.C_CU_J_PER_KG_K, 385.0)

    def test_material_and_reference(self):
        self.assertEqual(instance.ALPHA_CU_PER_K, 0.00393)
        self.assertEqual(instance.T_REF_K, 293.0)

    def test_beta_derivation(self):
        expected = (
            instance.ALPHA_CU_PER_K * instance.R2_I_OHM
            / (instance.C_CU_J_PER_KG_K * instance.M_CU_KG)
        )
        self.assertAlmostEqual(
            instance.BETA_PER_A2_S, expected, delta=1e-12 * abs(expected)
        )

    def test_beta_toroid_placeholder(self):
        self.assertIsNone(instance.BETA_TOROID)

    def test_legacy_drift_sweep(self):
        self.assertEqual(
            instance.LEGACY_DRIFT_SWEEP_PCT, [0.03, 0.05, 0.1, 0.3, 1.0, 3.0, 5.0]
        )


if __name__ == "__main__":
    unittest.main()
