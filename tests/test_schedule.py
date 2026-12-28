import json
from pathlib import Path
import unittest
from unittest.mock import patch

from vortex.case import Case
from vortex.schedule import schedule,select,validate


class ScheduleTests(unittest.TestCase):
    def setUp(self):
        self.c = Case.read("examples/propeller.json")
        self.p = json.loads(Path("examples/schedule.json").read_text())

    def test_global_path(self):
        self.p["max_pitch_step_deg"] = 1.5
        rows = [dict(trial=i+1,condition=i//2+1,rpm=r,collective_deg=a,
                     status="eligible",upper_Wh=e)
                for i,(r,a,e) in enumerate([(4550,0,1),(4800,0,2),(4550,0,1),
                                            (5050,1,2),(4800,3,3),(5050,.5,1)])]
        self.assertEqual(select(rows,self.p),([2,4,6],""))
        rows[3]["status"]="review"
        self.assertIn("condition 3",select(rows,self.p)[1])

    def test_bad_plans(self):
        for edit in [dict(max_rpm_step=-1),dict(conditions=[]),dict(rpms=[1,1]),
                     dict(collective_deg=[2,1]),dict(verify_cells_per_radius=8),
                     dict(tolerance_N=5),dict(power_pct=100),dict(unknown=1),dict(rpms=[True])]:
            with self.subTest(edit=edit),self.assertRaises(ValueError):
                validate(self.c,{**self.p,**edit})

    @staticmethod
    def result(case,control,monitor):
        return {"case":case.data(),"trim":{"trials":[1]},"target":control["target"]}

    @staticmethod
    def measured(result,case,plan):
        return dict(status="eligible",reason="",warnings="",thrust_N=result["target"],
                    power_W=case.rpm/100.,torque_Nm=.1,tip_mach=.22)

    def run_mock(self,plan,method=None):
        with patch("vortex.schedule.trim",side_effect=self.result),patch("vortex.schedule.stats",side_effect=method or self.measured):
            return schedule(self.c,plan)

    def test_allowances_and_energy(self):
        r = self.run_mock(self.p)
        self.assertEqual(len(r["verification"]),3)
        self.assertEqual(r["status"],"selected")
        self.assertAlmostEqual(r["upper_Wh"],45.5*1.005*180/3600)
        self.assertGreater(r["selected"][0]["thrust_lower_N"],3.8)
        for edit in (dict(max_power_W=45.6),dict(max_tip_mach=.21)):
            self.assertIsNone(self.run_mock({**self.p,**edit})["upper_Wh"])

    def test_failure_withholds(self):
        def check(result,c,p):
            if c.cells_per_radius==20 and c.axial_m_s==5:
                raise ValueError("No fine solution")
            return self.measured(result,c,p)
        r = self.run_mock(self.p,check)
        self.assertEqual(r["status"],"withheld")
        self.assertEqual(r["selected"],[])
        self.assertTrue(r["search_trials"])
        self.assertIn("condition 2",r["reason"])
        self.assertIn("No fine solution",r["verification"][1]["reason"])
