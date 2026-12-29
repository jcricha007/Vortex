import unittest
from dataclasses import replace

import numpy as np

from vortex.case import Case
from vortex.flight import analyze


class FlightTests(unittest.TestCase):
    def setUp(self):
        self.rotor = Case.read("examples/hover.json")

    def test_hover_and_ground_limit(self):
        free = analyze(self.rotor)
        a = free["summary"]
        self.assertEqual(a, free["free_air_axial"])
        self.assertAlmostEqual(a["blade_thrust_range_N"], 0.)
        self.assertAlmostEqual(a["Mx_Nm"], 0.)
        self.assertAlmostEqual(a["My_Nm"], 0.)
        area = np.pi*self.rotor.radius_m**2
        self.assertAlmostEqual(a["thrust_N"], 2*self.rotor.density_kg_m3*area*a["induced_m_s"]**2)
        near = analyze(self.rotor, height_R=1.)["summary"]
        self.assertAlmostEqual(near["ground_factor"], 15/16)
        self.assertGreater(near["thrust_N"], a["thrust_N"])
        self.assertLess(near["induced_m_s"], a["induced_m_s"])
        far = analyze(self.rotor, height_R=1e6)["summary"]
        self.assertAlmostEqual(far["thrust_N"], a["thrust_N"], places=7)

    def test_rotation_clocking_and_azimuth(self):
        current = analyze(self.rotor, 5., 1.)
        counter = analyze(replace(self.rotor, rotation=-1), 5., 1.)
        other = analyze(replace(self.rotor, phase_deg=30), 5., 1.)
        s, b, r = current["summary"], counter["summary"], current["azimuth"]
        self.assertGreater(r[18]["thrust_N"], r[54]["thrust_N"])
        self.assertGreater(s["ground_factor"], 15/16)
        self.assertAlmostEqual(s["thrust_N"], other["summary"]["thrust_N"])
        self.assertAlmostEqual(s["Mx_Nm"], -b["Mx_Nm"])
        self.assertAlmostEqual(s["torque_Nm"], -b["torque_Nm"])
        self.assertAlmostEqual(s["shaft_power_W"], b["shaft_power_W"])
        for key in ("thrust_N", "torque_Nm"):
            self.assertAlmostEqual(np.mean([p[key] for p in r])*self.rotor.blade_count, s[key])
        self.assertLess(abs(s["momentum_residual_N"]), 1e-7)
        self.assertAlmostEqual(current["azimuth"][18]["azimuth_deg"], 90.)
        self.assertAlmostEqual(counter["azimuth"][18]["azimuth_deg"], 270.)

    def test_bounds_and_warning(self):
        for args in (dict(samples=19), dict(speed_m_s=-1.), dict(height_R=.4),
                     dict(speed_m_s=self.rotor.tip_speed*self.rotor.root)):
            with self.assertRaises(ValueError):
                analyze(self.rotor, **args)
        with self.assertRaisesRegex(ValueError, "zero axial"):
            analyze(Case.read("examples/propeller.json"), 0., 1.)
        with self.assertRaisesRegex(ValueError, "single"):
            analyze(Case.read("examples/coaxial.json"))
        self.assertGreater(analyze(self.rotor, 10.)["summary"]["limited_samples"], 0)
        self.assertGreater(analyze(Case.read("examples/propeller.json"), 3.)["summary"]["shaft_power_W"], 0)

    def test_manual_cyclic_uses_absolute_azimuth(self):
        for direction in (1, -1):
            c = replace(self.rotor, phase_deg=30, rotation=direction)
            report = analyze(c, cos_deg=.4, sin_deg=-.5)
            s = report["summary"]
            self.assertGreater(s["Mx_Nm"], 0)
            self.assertGreater(s["My_Nm"], 0)
            self.assertEqual(report["zero_cyclic"], report["free_air_axial"])
            self.assertEqual(report["trim_history"], [])
            for row in report["azimuth"]:
                angle = np.deg2rad(row["azimuth_deg"])
                delta = .4*np.cos(angle)-.5*np.sin(angle)
                self.assertAlmostEqual(row["cyclic_deg"], delta)
                self.assertAlmostEqual(row["pitch_offset_deg"], c.collective_deg+delta)

    def test_trim_moments_with_fixed_collective(self):
        forward = analyze(self.rotor, 3, cos_deg=.3, sin_deg=-.1, trim=True)
        reverse = analyze(replace(self.rotor, rotation=-1, phase_deg=30), 3, samples=144, trim=True)
        self.assertLess(forward["controls"]["sin_deg"], 0)
        self.assertAlmostEqual(forward["controls"]["sin_deg"], -reverse["controls"]["sin_deg"], places=7)
        for report in (forward, reverse):
            self.assertTrue(report["controls"]["trimmed"])
            self.assertAlmostEqual(report["controls"]["cos_deg"], 0., places=7)
            self.assertGreater(abs(report["zero_cyclic"]["Mx_Nm"]), 20.)
            self.assertEqual(report["case"]["collective_deg"], 8.)
            norm = [np.hypot(step["Mx_Nm"], step["My_Nm"]) for step in report["trim_history"]]
            self.assertTrue(np.all(np.diff(norm) < 0))
            self.assertLess(norm[-1], report["trim_history"][-1]["tolerance_Nm"])
            self.assertLess(abs(report["summary"]["momentum_residual_N"]), 1e-7)
        hover = analyze(self.rotor, trim=True)
        self.assertEqual(hover["controls"]["amplitude_deg"], 0)
        self.assertEqual(len(hover["trim_history"]), 1)

    def test_trim_rejects_unsafe_extrapolation(self):
        # The continuous extremum lies between these clocked azimuths.
        with self.assertRaisesRegex(ValueError, "amplitude"):
            analyze(replace(self.rotor, phase_deg=7.5), samples=24, cos_deg=8.01)
        with self.assertRaisesRegex(ValueError, "amplitude"):
            analyze(self.rotor, cos_deg=6, sin_deg=6)
        with self.assertRaisesRegex(ValueError, "boolean"):
            analyze(self.rotor, trim="yes")
        with self.assertRaisesRegex(ValueError, "section data"):
            analyze(self.rotor, 10, trim=True)
        no_margin = replace(self.rotor, sections=(*self.rotor.sections[:-1], (.8,.1905,0.), (1.,.1905,-8.)))
        with self.assertRaisesRegex(ValueError, "authority"):
            analyze(no_margin, 2, trim=True)
