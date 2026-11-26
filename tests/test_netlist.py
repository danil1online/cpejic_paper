"""Unit tests for src/spice/netlist_gen.py + raw_reader.py (milestone M3a).

Run with: .venv/bin/python -m unittest discover tests
The knot-construction test verifies the core C1/NGSPICE contract: integrating
the piecewise-constant differential inductance L_diff from 0 to every knot
reproduces lambda(knot) within 1e-9 relative (doubled-knot construction with
machine-safe eps gaps, since ngspice-39 pwl() requires strictly ascending
abscissas).
"""
import os
import struct
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from src import instance as inst
from src.fem import bh_curve, geometry
from src.spice import netlist_gen, raw_reader


class TestKnotConstruction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo = geometry.derive_geometry()
        # S1 flux-domain operating point: peak current of the prescribed
        # lambda_anh(t) = PSI_M*sin(w t) excitation.
        cls.i_peak = float(bh_curve.i_from_lambda_anh(inst.PSI_M_WB, cls.geo))

    def test_pwl_points_strictly_ascending(self):
        points, knots, slopes = netlist_gen.build_l_pwl_points(
            lambda x: bh_curve.lambda_anh_vec(np.asarray(x), self.geo),
            self.i_peak)
        xs = points[0::2]
        self.assertTrue(len(xs) == len(points) // 2)
        self.assertTrue(np.all(np.diff(xs) > 0.0))
        # symmetric span around zero; zero current is a knot
        self.assertAlmostEqual(knots[0], -knots[-1], delta=1e-15)
        # zero current is (numerically) a knot: n_knots odd -> middle ~ 0
        self.assertLess(abs(knots[len(knots) // 2]), 1.0e-15)

    def test_knot_integration_exactness(self):
        # CONTRACT: int_0^{i_k} L_diff di == lambda_anh(i_k) within 1e-9
        # relative (S1: the pwl-L is built from the anhysteretic curve).
        lam_fn = (lambda x: bh_curve.lambda_anh_vec(np.asarray(x), self.geo))
        points, knots, slopes = netlist_gen.build_l_pwl_points(lam_fn,
                                                               self.i_peak)
        err = netlist_gen.integral_error(points, lam_fn, knots)
        self.assertLess(err, 1.0e-9)

    def test_between_knots_curvature_residual(self):
        # Between knots the chord integral deviates from lambda_anh by the
        # O(d^2) curvature residual (exactness is a knot property); bound it
        # loosely.
        lam_fn = (lambda x: bh_curve.lambda_anh_vec(np.asarray(x), self.geo))
        points, knots, slopes = netlist_gen.build_l_pwl_points(lam_fn,
                                                               self.i_peak)
        xs = np.asarray(points[0::2])
        ys = np.asarray(points[1::2])
        for probe in (0.3 * self.i_peak, -0.7 * self.i_peak):
            sgrid = np.sort(np.concatenate([[0.0], xs[(xs > 0) & (xs < probe)]
                                            if probe > 0 else
                                            xs[(xs < 0) & (xs > probe)], [probe]]))
            lv = np.interp(sgrid, xs, ys)
            integral = float(np.trapezoid(lv, sgrid))
            if probe < 0:
                integral = -integral          # signed integral from 0 to probe
            target = float(np.asarray(lam_fn(probe)).reshape(-1)[0])
            self.assertLess(abs(integral - target) / abs(target), 1.0e-6)


class TestRawReader(unittest.TestCase):
    def test_roundtrip_synthetic(self):
        # build a minimal ngspice-style raw file and parse it back
        nvars, npoints = 3, 5
        names = ["time", "v(n1)", "i(vm)"]
        values = np.arange(npoints * nvars, dtype="<f8").reshape(npoints, nvars)
        header = (b"Title: synthetic\nDate: now\nPlotname: Transient Analysis\n"
                  b"Flags: real\nNo. Variables: 3\nNo. Points: 5\nVariables:\n"
                  b"\t0\ttime\ttime\n\t1\tv(n1)\tvoltage\n"
                  b"\t2\ti(vm)\tcurrent\nBinary:\n")
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "synth.raw"
            p.write_bytes(header + values.tobytes())
            rd = raw_reader.read_raw(p)
            self.assertEqual(rd.names, names)
            np.testing.assert_array_equal(rd.values, values)
            np.testing.assert_array_equal(rd.time, values[:, 0])
            np.testing.assert_array_equal(rd.vector("I(Vm)"), values[:, 2])


class TestNetlistText(unittest.TestCase):
    def test_netlist_contains_required_elements(self):
        with tempfile.TemporaryDirectory() as td:
            t = np.linspace(0.0, 0.06, 1201)
            i_wave = 3.0e-3 * np.sin(2.0 * np.pi * 50.0 * t)
            geo = geometry.derive_geometry()
            i_peak = float(bh_curve.i_from_lambda_anh(inst.PSI_M_WB, geo))
            points, _, _ = netlist_gen.build_l_pwl_points(
                lambda x: bh_curve.lambda_anh_vec(np.asarray(x), geo),
                i_peak)
            p = netlist_gen.build_netlist(
                Path(td) / "t.cir", t, i_wave, 10.5, points,
                dt=5.0e-5, stop=0.06, raw_relpath="t.raw")
            text = p.read_text(encoding="ascii")
            for token in ("I_exc 0 n1 PWL(", "Vm n1 n2 DC 0", "R1 n2 n3",
                          "L1 n3 0 L={pwl(i(Vm),", ".tran", "write t.raw"):
                self.assertIn(token, text)
            self.assertNotIn("ddt(", text)
            self.assertNotIn("d(i(", text.lower())


if __name__ == "__main__":
    unittest.main()
