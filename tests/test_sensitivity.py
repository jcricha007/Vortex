import csv
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from vortex.case import Case
from vortex.sensitivity import changes, sensitivity_axes
from vortex.study import study


class SensitivityTests(unittest.TestCase):
    def test_physical_points_held_fixed(self):
        plan = dict(axes=dict(rpm=[900,1200], cells_per_radius=[16,8,12]))
        rows = [dict(point=i+1, rpm=rpm, cells_per_radius=n, thrust_N=rpm+n, power_W=n*2,
                     torque_Nm=n-12, status="eligible")
                for i,(rpm,n) in enumerate((rpm,n) for rpm in (900,1200) for n in (16,8,12))]
        rows[2]["status"] = "unsettled"
        rows[3]["status"] = "outside limits"
        expected = changes(plan,rows)
        self.assertEqual([(p["from_point"],p["to_point"]) for p in expected],
                         [(2,3),(3,1),(5,6),(6,4)])
        for p in expected[:2]:
            self.assertIn("#3 unsettled",p["status"])
            self.assertIsNone(p["delta_power_W"])
            self.assertIsNone(p["thrust_N_change_pct"])
        for p in expected[2:]:
            self.assertEqual(p["fixed_value"],1200)
            self.assertEqual(p["delta_torque_Nm"],4)
            self.assertEqual(p["delta_thrust_N"],4)
        self.assertAlmostEqual(expected[-1]["power_W_change_pct"],100/3)
        self.assertEqual(expected[-1]["status"],"compared")

    def test_two_numerical_axes(self):
        plan = dict(axes=dict(domain_scale=[1,2], cells_per_radius=[12,8,16]))
        rows = [dict(point=i+1, domain_scale=d, cells_per_radius=n, status="eligible",
                     thrust_N=d*n, power_W=d**2*n)
                for i,(d,n) in enumerate((d,n) for d in (1,2) for n in (12,8,16))]
        pairs = changes(plan, rows)
        self.assertEqual(len(pairs),7)
        self.assertEqual(sum(p["axis"]=="domain_scale" for p in pairs),3)
        for p in pairs:
            self.assertGreater(p["to_value"],p["from_value"])
            self.assertNotEqual(p["fixed_axis"],p["axis"])
            self.assertGreater(p["delta_thrust_N"],0)

    def test_operating_mode_when_grid_fixed(self):
        self.assertEqual(sensitivity_axes(dict(axes={"cells_per_radius":[12],"rpm":[900,1200]})),[])
        self.assertEqual(sensitivity_axes(dict(axes={"wake_core_R":[.02,.05]})),["wake_core_R"])

    def test_wake_sampling_export(self):
        case = replace(Case.read("examples/coaxial.json"), cells_per_radius=8)
        plan = dict(axes=dict(wake_steps_per_rev=[72,36]), wake=True)
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)/"sampling"
            report = study(case, plan, out=out)
            self.assertTrue(report["complete"])
            self.assertIsNone(report["baseline"])
            for r in report["rows"]:
                self.assertIsNone(r["rank"])
                self.assertIsNone(r["delta_thrust_N"])
            self.assertEqual(report["sensitivity_axes"],["wake_steps_per_rev"])
            self.assertEqual(json.loads((out/"study.json").read_text())["sensitivity"],report["sensitivity"])
            with (out/"sensitivity.csv").open(newline="") as f:
                change, = csv.DictReader(f)
            a,b = report["rows"]
            self.assertEqual(change["status"],"compared")
            self.assertEqual(change["from_point"],"2")
            self.assertAlmostEqual(float(change["delta_thrust_rms_N"]),a["thrust_rms_N"]-b["thrust_rms_N"])
