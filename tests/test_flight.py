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
