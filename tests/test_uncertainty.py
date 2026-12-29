from dataclasses import replace
from unittest.mock import patch
import unittest

from vortex.case import Case
from vortex.optimize import setup
from vortex.output import csv_text
from vortex.uncertainty import assess,interval,scenarios


def pair(saving=.05):
    def item(power):
        return dict(power_W=power,error_N=.001,collective_deg=2.,
                    trials=[dict(thrust_N=t,shaft_power_W=power+(t-3)*2) for t in [2.,3.]])
    return dict(status="matched",mismatch_N=0.,points=dict(baseline=item(40.),selected=item(40.-saving)))


class UncertaintyTests(unittest.TestCase):
    def setUp(self):
        self.case=replace(Case.read("examples/hover.json"), cells_per_radius=8)
        self.plan=dict(bounds=dict(rpm=[1100,1300]),budget=3,min_thrust_N=300,
                       match_thrust=dict(bounds_deg=[3.,8.],tolerance_N=.01),
                       verify_cells_per_radius=10, uncertainty=dict(power_W=.01))
        self.report=dict(plan=self.plan,best=1,best_case=self.case.data(),matched_thrust=pair())

    def test_sum_two_reading_bounds_and_trim(self):
        p=pair()
        result=interval(p,dict(power_W=.01,power_pct=.1))
        self.assertAlmostEqual(result["reading_allowance_W"],.02+.001*(40+39.95))
        self.assertAlmostEqual(result["trim_allowance_W"],.004)
        self.assertAlmostEqual(result["lower_W"],.05-.09995-.004)
        self.assertAlmostEqual(result["upper_W"],.05+.09995+.004)
        p["points"]["baseline"]["trials"].pop()
        self.assertEqual(interval(p,{})["status"],"withheld")
        p["points"]["baseline"]["error_N"]=0.
        self.assertEqual(interval(p,{})["status"],"evaluated")

    def test_frozen_winner_and_conditions(self):
        self.plan["uncertainty"].update(grids=[8,12],conditions=[dict(density_kg_m3=1.2)])
        self.assertEqual(len(scenarios(self.case,self.plan)),6)
        with patch("vortex.optimize._compare",return_value=pair()) as solve:
            r=assess(self.case,self.report)
        self.assertEqual(solve.call_count,5)
        self.assertEqual(r["status"],"lower power")
        self.assertEqual(self.report["best_case"]["density_kg_m3"],1.225)
        self.assertEqual(r["rows"][-1]["density_kg_m3"],1.2)
        for item in solve.call_args_list:
            c,trial=item.args[:2]
            self.assertEqual(trial["best_case"]["density_kg_m3"],c.density_kg_m3)
        self.assertEqual(len(csv_text(r["rows"]).splitlines()),7)

    def test_rank_reversal_and_failure(self):
        with patch("vortex.optimize._compare",return_value=pair(-.2)):
            r=assess(self.case,self.report)
            self.assertEqual(r["status"],"unresolved")
            self.assertEqual(r["worst_scenario"],1)
            self.report["matched_thrust"]=pair(-.12)
            self.assertEqual(assess(self.case,self.report)["status"],"higher power")
        with patch("vortex.optimize._compare",return_value=dict(status="withheld",reason="limit")):
            r=assess(self.case,self.report)
        self.assertEqual(r["status"],"withheld")
        self.assertIsNone(r["lower_W"])
        self.assertIn("limit",csv_text(r["rows"]))

    def test_validate(self):
        for bad in [{},dict(power_pct=True),dict(power_pct=-1),dict(power_W=.1,grids=[61]),
                    dict(power_pct=1,conditions=[dict(rpm=1200)]),dict(power_W=1,conditions=[dict(axial_m_s=0)])]:
            with self.assertRaises(ValueError):
                setup(self.case,dict(self.plan,uncertainty=bad))
        del self.plan["match_thrust"]
        with self.assertRaises(ValueError):
            setup(self.case,self.plan)
