import csv
import io
import json
import unittest
from dataclasses import replace
from math import fsum

from vortex.case import Case
from vortex.loads import blade_loads
from vortex.output import records
from vortex.solver import Run


class BladeLoadTests(unittest.TestCase):
    def setUp(self):
        self.stage = dict(blade_count=2, phase_deg=90, origin_m=[0,0,.35], root=.2,
                          rings=dict(r_over_R=[.4,.8], dr_m=[.4,.4], dT_N=[20,40], dQ_Nm=[4,8]),
                          summary=dict(thrust_N=60, torque_Nm=12))
        self.example = dict(case=dict(radius_m=1), stages=[self.stage], warnings=[],
                            summary=dict(converged=True, thrust_N=60, torque_Nm=12))

    def test_two_strips_and_shifted_root(self):
        report, forces, roots = blade_loads(self.example)
        cut, mid, tip = report["stages"][0]["cuts"]
        self.assertAlmostEqual(cut["axial_N"], -30)
        self.assertAlmostEqual(cut["tangent_N"], -10)
        self.assertAlmostEqual(cut["flap_Nm"], 14)
        self.assertAlmostEqual(cut["edge_Nm"], -4)
        self.assertAlmostEqual(mid["flap_Nm"], 4)
        self.assertEqual(tip["flap_Nm"], 0)
        self.assertEqual(tip["axial_N"], 0)
        self.assertEqual(len(forces), 4)
        self.assertAlmostEqual(forces[0]["y_m"], .4)
        self.assertAlmostEqual(forces[0]["z_m"], .35)
        self.assertAlmostEqual(forces[0]["Fx_N"], 5)
        self.assertAlmostEqual(forces[0]["axial_N_m"], -25)
        self.assertAlmostEqual(roots[0]["Mx_Nm"], -14)
        self.assertAlmostEqual(roots[1]["Mx_Nm"], 14)
        self.assertAlmostEqual(roots[0]["Mz_Nm"], -4)

    def test_reject_inconsistent_result(self):
        self.stage["rings"]["dQ_Nm"][1] += .1
        with self.assertRaisesRegex(ValueError, "stage torque"):
            blade_loads(self.example)
        self.stage["rings"]["dr_m"][0] = .2
        with self.assertRaisesRegex(ValueError, "radius"):
            blade_loads(self.example)

    def test_unsettled_handoff_withheld(self):
        result = Run(replace(Case.read("examples/hover.json"), max_steps=1)).solve()
        self.assertNotIn("blade-loads.json", records(result))
        with self.assertRaisesRegex(ValueError, "converged"):
            blade_loads(result)

    def test_real_coaxial_export(self):
        c = replace(Case.read("examples/coaxial.json"), cells_per_radius=8, phase_deg=13,
                    secondary=dict(spacing_R=.35, rotation=-1, blade_count=3, phase_deg=47, root_cutout=.21))
        result = Run(c).solve()
        files = records(result)
        report = json.loads(files["blade-loads.json"])
        self.assertEqual([s["blade_count"] for s in report["stages"]], [2,3])
        rows = list(csv.DictReader(io.StringIO(files["blade-strips.csv"])))
        roots = list(csv.DictReader(io.StringIO(files["blade-roots.csv"])))
        self.assertEqual(len(roots), 5)
        for i, stage in enumerate(result["stages"], 1):
            for data in (rows, roots):
                part = [r for r in data if int(r["stage"]) == i]
                self.assertAlmostEqual(fsum(float(r["Fz_N"]) for r in part), -stage["summary"]["thrust_N"])
                moment = fsum(float(r["x_m"])*float(r["Fy_N"]) - float(r["y_m"])*float(r["Fx_N"])
                              + float(r.get("Mz_Nm",0)) for r in part)
                self.assertAlmostEqual(moment, -stage["summary"]["torque_Nm"])
                self.assertAlmostEqual(fsum(float(r["Fx_N"]) for r in part), 0)
                self.assertAlmostEqual(fsum(float(r["Fy_N"]) for r in part), 0)
            self.assertAlmostEqual(report["stages"][i-1]["cuts"][0]["r_over_R"], stage["root"])
