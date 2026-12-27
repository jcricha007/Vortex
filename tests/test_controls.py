import json
import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.__main__ import cases, parser
from vortex.case import Case
from vortex.output import records
from vortex.solver import Run
from vortex.trim import adjust, trim
from vortex.wake import simulate


class ControlTests(unittest.TestCase):
    def setUp(self):
        self.pair = replace(Case.read("examples/coaxial.json"), cells_per_radius=8)
        self.settings = dict(control="secondary_collective_deg", metric="torque_Nm",
                             low=8., high=14., tolerance=.1, target=0.)

    def test_ratio_and_fixed_speed(self):
        c = replace(self.pair, secondary=dict(spacing_R=.3, rpm_ratio=.8))
        self.assertEqual(c.secondary_case().rpm, 1000)
        self.assertEqual(adjust(c,"rpm",1000).secondary_case().rpm,800)
        fixed = adjust(c, "secondary_rpm", 1125)
        self.assertNotIn("rpm_ratio", fixed.secondary)
        self.assertEqual(replace(fixed, rpm=1300).secondary_case().rpm,1125)
        for data in (dict(rpm_ratio=0),dict(rpm_ratio=1,rpm=500),dict(rpm_ratio=True)):
            with self.assertRaises(ValueError):
                replace(c, secondary=dict(spacing_R=.3, **data))

    def test_cli_links(self):
        args = parser().parse_args(["run","examples/hover.json","--out","unused","--spacing",".35",
                                    "--primary-rotation","-1","--secondary-phase","25","--primary-phase","5",
                                    "--rpm","1000","1200","--rpm-ratio",".9","--secondary-blades","3"])
        plan = cases(args)
        self.assertEqual([c.secondary_case().rpm for c in plan],[900,1080])
        self.assertEqual(plan[0].secondary_case().rotation,1)
        self.assertEqual(plan[0].secondary_case().phase_deg,25)
        self.assertEqual(plan[0].secondary_case().blade_count,3)

    def test_rotor_wake_settings(self):
        c=replace(self.pair, wake_revolutions=2, wake_core_R=.05, wake_steps_per_rev=36)
        w=simulate(Run(Case.parse(c.data())).solve())
        self.assertEqual(w["core_R"],.05)
        self.assertEqual(len(w["stages"][1]["history"]),73)
        for kw in (dict(wake_steps_per_rev=25.5),dict(wake_core_R=.5),dict(wake_enabled=1)):
            with self.assertRaises(ValueError):
                replace(c, **kw)

    def test_trim_real_torque(self):
        result = trim(self.pair, self.settings)
        self.assertTrue(result["summary"]["converged"])
        self.assertLessEqual(abs(result["summary"]["torque_Nm"]), .1)
        self.assertEqual(result["case"]["secondary"]["collective_deg"],result["trim"]["setting"])
        self.assertEqual(json.loads(records(result)["trim.json"])["settings"],self.settings)
        self.assertNotIn("collective_deg", self.pair.secondary)

    def test_trim_failure_modes(self):
        with self.assertRaisesRegex(ValueError,"step limit"):
            trim(replace(self.pair,max_steps=1),self.settings)
        with patch("vortex.trim.Run.solve",return_value={"summary":dict(
                torque_Nm=10, thrust_N=200, shaft_power_W=100, steps=3, converged=True)}):
            with self.assertRaisesRegex(ValueError,"outside bracket"):
                trim(self.pair,self.settings)
        for kw in (dict(tolerance=0),dict(low=14),dict(target=None),dict(high=95)):
            with self.assertRaises(ValueError):
                trim(self.pair,dict(self.settings,**kw))
        with self.assertRaisesRegex(ValueError,"two active"):
            trim(replace(self.pair,secondary=None),self.settings)
