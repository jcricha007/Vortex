import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.case import Case
from vortex.envelope import prepare
from vortex.optimize import optimize,setup


class EnvelopeTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read("examples/hover.json"),cells_per_radius=8)
        self.plan = dict(bounds={"rpm":[1150,1350]},budget=3,min_thrust_N=300.,
                         envelope=dict(conditions=[dict(axial_m_s=1.)],
                                       power_pct=1.,power_W=1.,thrust_pct=1.,thrust_N=1.))

    @staticmethod
    def stats(_,case,plan):
        power = {1150:(85,180),1250:(90,130),1350:(105,111)}[case.rpm][int(case.axial_m_s)]
        return dict(status="eligible",thrust_N=310.,power_W=power,reason="",warnings="",
                    torque_Nm=.7,tip_mach=.4,steps=1)

    def run_search(self,plan,measure=None):
        with patch("vortex.optimize.Run"),patch("vortex.optimize.stats",side_effect=measure or self.stats):
            return optimize(self.case,plan)

    def test_worst_condition_changes_winner(self):
        nominal = self.plan.copy()
        del nominal["envelope"]
        self.assertEqual(self.run_search(nominal)["best_case"]["rpm"],1150)
        r = self.run_search(self.plan)
        self.assertEqual(r["best_case"]["rpm"],1350)
        self.assertEqual(r["best_case"]["axial_m_s"],0.)
        self.assertEqual(len(r["operating_points"]),6)
        winner = r["rows"][r["best"]-1]
        self.assertAlmostEqual(winner["power_upper_W"],113.11)
        self.assertAlmostEqual(winner["thrust_lower_N"],305.9)
        self.assertEqual(winner["power_condition"],2)
        self.assertEqual(winner["power_W"],105.)

    def test_allowances_apply_to_limits(self):
        for change in [dict(max_power_W=112),dict(min_thrust_N=306)]:
            report = self.run_search({**self.plan,**change})
            self.assertIsNone(report["best"])
            self.assertTrue(all(r["status"]=="outside limits" for r in report["rows"]))

    def test_fine_grid_failure_withholds(self):
        def measure(result,case,plan):
            if case.cells_per_radius>8 and case.axial_m_s>0:
                raise ValueError("cannot evaluate condition")
            return self.stats(result,case,plan)
        r = self.run_search(dict(self.plan,verify_cells_per_radius=10),measure)
        self.assertIsNone(r["best_case"])
        self.assertIn("Condition 2",r["verification"]["reason"])
        self.assertEqual(len(r["operating_points"]),8)
        self.assertTrue(r["operating_points"][-1]["verification"])

    def test_untrusted_and_guarded_selection(self):
        def measure(result,case,plan):
            row = self.stats(result,case,plan)
            if case.rpm==1350 and case.axial_m_s:
                row.update(status="review",reason="polar")
            return row
        report = self.run_search(self.plan,measure)
        self.assertEqual(report["best_case"]["rpm"],1250)

    def test_infeasible_airspeed_retains_condition_record(self):
        self.case = replace(self.case,speed_of_sound_m_s=335.)
        plan = dict(self.plan,envelope=dict(conditions=[dict(axial_m_s=150.)]))
        r = self.run_search(plan,lambda result,c,p:self.stats(result,replace(c,axial_m_s=0.),p))
        self.assertEqual(len(r["operating_points"]),6)
        failed = r["operating_points"][-1]
        self.assertEqual((failed["status"],failed["axial_m_s"]),("failed",150.))
        self.assertIn("Mach",failed["reason"])
        self.assertIn("Condition 2",r["rows"][-1]["reason"])

    def test_conditions_and_retrim(self):
        for invalid in [{},dict(conditions=[dict(axial_m_s=0)]),dict(conditions=[dict(rpm=1000)]),
                        dict(conditions=[dict(axial_m_s=2)],power_pct=True),
                        dict(conditions=[dict(axial_m_s=2)],thrust_pct=100)]:
            with self.assertRaises(ValueError):
                setup(self.case,dict(self.plan,envelope=invalid))
        plan = dict(self.plan,match_thrust=dict(bounds_deg=[2,10],tolerance_N=.05))
        out = prepare(self.case,plan)
        self.assertEqual(out["uncertainty"],dict(conditions=[dict(axial_m_s=1.)],power_W=1.,power_pct=1.))
        self.assertNotIn("uncertainty",plan)
        with self.assertRaises(ValueError):
            setup(self.case,dict(plan,uncertainty=dict(conditions=[dict(axial_m_s=3.)])))
