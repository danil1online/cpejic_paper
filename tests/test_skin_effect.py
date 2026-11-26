"""Unit tests for series (e): skin effect / frequency boundary (M3b-e)."""
import importlib.util
import sys
from pathlib import Path

import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

NGSOLVE_AVAILABLE = importlib.util.find_spec("ngsolve") is not None

from src.fem import skin_effect as se  # noqa: E402


class TestSkinEffect(unittest.TestCase):

    def test_lowx_expansion_coefficient(self):
        """R_ac/R_dc = 1 + x_a^4/48 + O(x_a^6) (master plan coefficient)."""
        for f in (20.0, 50.0):
            r = se.ratio_analytic(f)
            xa = se.x_a_of_f(f)
            coef = (r - 1.0) / xa ** 4
            self.assertLess(abs(coef - 1.0 / 48.0) / (1.0 / 48.0), 1e-5)

    @unittest.skipUnless(NGSOLVE_AVAILABLE, "ngsolve is not installed; FEM tests are skipped")
    def test_fem_lowf_limit(self):
        """FEM ratio at 50 Hz equals 1 + x_a^4/48 within 1e-4 (e2_lowf_limit)."""
        r = se.ratio_fem(50.0)
        xa = se.x_a_of_f(50.0)
        self.assertLess(abs(r - (1.0 + xa ** 4 / 48.0)), 1e-4)

    @unittest.skipUnless(NGSOLVE_AVAILABLE, "ngsolve is not installed; FEM tests are skipped")
    def test_ratio_monotonic_in_f(self):
        """R_ac/R_dc strictly increases with f, analytic and FEM."""
        ra = [se.ratio_analytic(f) for f in se.FREQS_HZ]
        self.assertTrue(all(b > a for a, b in zip(ra, ra[1:])))
        rf = [se.ratio_fem(f) for f in se.FREQS_HZ]
        self.assertTrue(all(b > a for a, b in zip(rf, rf[1:])))


if __name__ == "__main__":
    unittest.main()
