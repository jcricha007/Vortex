import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from vortex.case import Case
from vortex.solver import Run
from vortex.study import compare, design, point_case, study


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = replace(Case.read("examples/coaxial.json"),cells_per_radius=8)
        cls.mean = Run(cls.c).solve()

    def test_combinations_and_overrides(self):
        axes={"rpm":[1100,1200],"rpm_ratio":[1.,.8]}
        c=replace(self.c,secondary=dict(self.c.secondary,rpm=875))
        pts=design(c,{"axes":axes})
        self.assertEqual([point_case(c,p,False).secondary_case().rpm for p in pts],[1100,880,1200,960])
        self.assertEqual(c.secondary_case().rpm,875)

    def test_invalid_plans(self):
        for axes in ({},{"unknown":[1]},{"rpm":[22,22]},{"rpm":[True]},{"secondary_phase_deg":[0]},
                     {"secondary_rpm":[900],"rpm_ratio":[.9]},{"cells_per_radius":[12.5]}):
            with self.assertRaises(ValueError):
                design(self.c,dict(axes=axes))
        with self.assertRaisesRegex(ValueError,"second rotor"):
            design(replace(self.c,secondary=None),dict(axes={"spacing_R":[.4]}))

    def test_missing_points_and_checkpoints(self):
        c=replace(self.c,max_steps=1)
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"mixed"
            data=study(c,dict(axes={"rpm":[0,1200]}),out=out)
            self.assertEqual([r["status"] for r in data["rows"]],["failed","unsettled"])
            self.assertTrue(data["complete"])
            self.assertIsNone(data["baseline"])
            self.assertTrue(all(r["rank"] is None for r in data["rows"]))
            self.assertEqual(json.loads((out/"study.json").read_text())["rows"],data["rows"])
            self.assertTrue((out/"point-002/field.vtk").exists())
            self.assertFalse((out/"point-001").exists())
            with self.assertRaises(FileExistsError):
                study(c,data["plan"],out=out)

    def test_phase_reuse_and_summed_power(self):
        with patch("vortex.study.Run.solve",return_value=self.mean) as solve:
            plan={"axes":{"secondary_phase_deg":[0,30]}, "wake":True}
            data=study(self.c,plan)
            self.assertEqual(solve.call_count,1)
        first,second=data["rows"]
        self.assertAlmostEqual(first["power_W"], (first["Q1_Nm"]-first["Q2_Nm"])*self.c.omega)
        self.assertNotEqual(first["swing2_N"],second["swing2_N"])
        self.assertGreater(first["thrust_rms_N"],0)
        self.assertGreater(first["torque_rms_Nm"],0)
        self.assertIsNotNone(first["thrust_peak_Hz"])
        self.assertEqual(first["delta_thrust_N"],0)
        self.assertEqual(sorted(r["rank"] for r in data["rows"]),[1,2])

    def test_filter_and_rank(self):
        with patch("vortex.study.Run.solve",return_value=self.mean):
            r=study(self.c,{"axes":{"rpm":[1250]},"max_abs_torque_Nm":0})["rows"][0]
            self.assertEqual(r["status"],"outside limits")
            self.assertIsNone(r["rank"])
        rows=[dict(point=i,status=s,power_W=p,thrust_N=500) for i,(s,p) in
              enumerate([("unsettled",2),("outside limits",3),("eligible",10),("eligible",8)],1)]
        self.assertEqual(compare(rows),2)
        self.assertEqual(rows[-1]["rank"],1)
        self.assertEqual(rows[-1]["delta_power_W"],5)
        self.assertNotIn("rank",rows[0])
