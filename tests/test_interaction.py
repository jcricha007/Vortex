from dataclasses import replace
import math
import unittest
from unittest.mock import patch

from vortex.case import Case
from vortex.interaction import REFERENCE, reference, study, isolated_lower


class InteractionTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read(REFERENCE),cells_per_radius=8)

    def test_reference_requires_matched_controls(self):
        c = self.case
        self.assertEqual(reference(c),(.0059,.0038))
        for delta in (dict(secondary=None),dict(axial_m_s=1),dict(density_kg_m3=1.1),
                      dict(secondary=dict(c.secondary,collective_deg=9)),
                      dict(secondary=dict(c.secondary,spacing_R=.23)),dict(rpm=3101)):
            self.assertIsNone(reference(replace(c,**delta)))

    def test_signed_power_and_cached_isolates(self):
        c = self.case
        calls = []
        out = study(c,[c.secondary["spacing_R"],.5],[-1,1],
                    lambda **r:calls.append(r["point"]))
        self.assertEqual(out["solves"],7)
        self.assertEqual(sorted(set(calls)),list(range(1,8)))
        self.assertEqual(len(out["rows"]),4)
        self.assertEqual(len(out["stages"]),8)
        self.assertEqual(sum(x["upper_measured_CT"] is not None for x in out["rows"]),1)
        self.assertAlmostEqual(out["rows"][0]["upper_CT"],.00504208,places=7)
        for i,r in enumerate(out["rows"]):
            self.assertEqual(r["status"],"eligible")
            a,b = out["stages"][i*2:i*2+2]
            self.assertAlmostEqual(a["torque_Nm"]+b["torque_Nm"],r["net_torque_Nm"])
            self.assertEqual(math.copysign(1,b["torque_Nm"]),r["relative_rotation"])
            self.assertAlmostEqual(r["power_W"],sum(x["torque_Nm"]*x["rotation"]*c.omega for x in (a,b)))
            self.assertAlmostEqual(r["thrust_ratio"],r["thrust_N"]/sum(
                x["isolated_thrust_N"] for x in (a,b)))
            for s in (a,b):
                rings = [p for p in out["profiles"] if all(p[k]==s[k] for k in
                         ("stage","relative_rotation","spacing_R"))]
                self.assertAlmostEqual(sum(p["delta_dT_N"] for p in rings),s["delta_thrust_N"])
                self.assertAlmostEqual(sum(p["delta_dQ_Nm"] for p in rings),s["delta_torque_Nm"])

    def test_secondary_ratio_and_exclusions(self):
        c = replace(self.case,rotation=-1,secondary=dict(spacing_R=.3,rotation=1,rpm_ratio=.95,
                    zero_lift_deg=[(.2,-1.),(1.,0.)],blade_count=3))
        from vortex.grid import Grid
        self.assertAlmostEqual(Grid(c).nu,Grid(isolated_lower(c)).nu)
        row=study(c)["stages"][1]
        self.assertAlmostEqual(row["rpm"],.95*c.rpm)
        self.assertAlmostEqual(row["shaft_power_W"],row["torque_Nm"]*c.omega*.95)
        capped = replace(self.case,polar=[[-.1,.6,.02],[.1,.7,.02]])
        out=study(capped)
        self.assertEqual(out["rows"][0]["status"],"review")
        self.assertIsNone(out["rows"][0]["power_ratio"])
        self.assertIsNone(out["profiles"][0]["delta_dQ_Nm"])
        limited=study(replace(c,max_steps=1))
        self.assertEqual(limited["rows"][0]["status"],"unsettled")
        self.assertEqual(limited["stages"],[])

    def test_validate_plan_before_solving(self):
        with patch("vortex.interaction.Run") as solver:
            for gaps,hands in [([.3,0],None),([],None),([.3,.3],None),([.3],[0]),([.3],[1,1])]:
                with self.assertRaises(ValueError):
                    study(self.case,gaps,hands)
            solver.assert_not_called()
