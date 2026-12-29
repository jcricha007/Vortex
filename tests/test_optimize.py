import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from vortex.case import Case
from vortex.optimize import _compare, candidate, optimize, setup


class SearchTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read("examples/hover.json"), cells_per_radius=8)
        self.plan = dict(bounds={"rpm": [1150, 1350]}, min_thrust_N=300., budget=3)

    def test_full_search_and_finer_replay(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp) / "run"
            events = []
            report = optimize(self.case, dict(self.plan, verify_cells_per_radius=10),
                              emit=lambda **event: events.append(event), out=folder)
            self.assertEqual(len(report["rows"]), 3)
            self.assertEqual(report["best"], 2)
            self.assertEqual(report["best_case"]["rpm"], 1150.)
            self.assertTrue(report["complete"])
            self.assertTrue(any(e.get("verification") == 10 for e in events))
            self.assertEqual(Case.read(folder / "selected/case.json").cells_per_radius, 10)
            self.assertTrue((folder / "selected/blade-strips.csv").is_file())
            self.assertEqual(json.loads((folder / "optimization.json").read_text())["best"], report["best"])
            self.assertEqual(len((folder / "trials.csv").read_text().splitlines()), 4)
            self.assertAlmostEqual(json.loads((folder / "selected/summary.json").read_text())["summary"]["thrust_N"],
                                   report["verification"]["thrust_N"])
            with self.assertRaises(FileExistsError):
                optimize(self.case, self.plan, out=folder)

    def test_constraints_and_unsettled(self):
        result = optimize(replace(self.case, max_steps=1), self.plan)
        self.assertFalse(result["best"])
        self.assertTrue(all(r["status"] == "unsettled" for r in result["rows"]))
        with patch("vortex.optimize.Run"), patch("vortex.optimize.stats", return_value={
                "status":"eligible", "power_W":10., "thrust_N":350., "torque_Nm":1., "tip_mach":.35}):
            result = optimize(self.case, dict(self.plan, max_tip_mach=.3))
        self.assertIsNone(result["best_case"])
        self.assertEqual(result["rows"][0]["reason"], "max_tip_mach")

    def test_equal_thrust_preserves_selection_and_export(self):
        plan = dict(self.plan, verify_cells_per_radius=10,
                    match_thrust=dict(bounds_deg=[3.,8.], tolerance_N=.05))
        with tempfile.TemporaryDirectory() as temp:
            events = []
            out = Path(temp)/"search"
            r = optimize(self.case, plan, emit=lambda **event: events.append(event), out=out)
            check = r["matched_thrust"]
            self.assertEqual(check["status"], "matched", check["reason"])
            self.assertEqual(check["cells_per_radius"], 10)
            self.assertLessEqual(check["mismatch_N"], .05)
            self.assertEqual(r["best_case"]["collective_deg"], 8)
            self.assertEqual(Case.read(out/"selected/case.json").collective_deg, 8)
            self.assertEqual({e["matching"] for e in events if "matching" in e}, {"baseline","selected"})
            points = check["points"]
            for label, rpm in (("baseline",1250), ("selected",1150)):
                folder = out/"matched"/label
                case = Case.read(folder/"case.json")
                self.assertEqual(case.cells_per_radius, 10)
                self.assertEqual(case.rpm, rpm)
                self.assertFalse(case.wake_enabled)
                self.assertEqual(case.collective_deg, points[label]["collective_deg"])
                self.assertLess(abs(points[label]["thrust_N"]-300), .025)
                self.assertEqual(json.loads((folder/"trim.json").read_text())["trials"], points[label]["trials"])
            saved = points["baseline"]["power_W"]-points["selected"]["power_W"]
            self.assertAlmostEqual(check["saving_W"], saved)
            self.assertAlmostEqual(check["saving_percent"], 100*saved/points["baseline"]["power_W"])

    def test_match_failure_keeps_winner_and_withholds_saving(self):
        plan = dict(self.plan, match_thrust=dict(bounds_deg=[7.5,8.], tolerance_N=.05))
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)/"search"
            r = optimize(self.case, plan, out=out)
            self.assertEqual(r["best"], 2)
            self.assertIsNone(r["matched_thrust"]["saving_W"])
            self.assertIn("outside bracket", r["matched_thrust"]["reason"])
            self.assertFalse((out/"matched").exists())
            self.assertTrue((out/"selected/case.json").is_file())
        r = optimize(replace(self.case, max_steps=1), plan)
        self.assertEqual(r["matched_thrust"]["status"], "withheld")
        self.assertIsNone(r["matched_thrust"]["saving_percent"])

    def test_match_rechecks_quality_and_freezes_secondary(self):
        pair = replace(self.case, secondary=dict(spacing_R=.25))
        plan = dict(self.plan, match_thrust=dict(bounds_deg=[3.,8.], tolerance_N=.05), max_tip_mach=.5)
        report = dict(plan=plan, best=1, best_case=pair.data())
        def point(c, settings, monitor):
            actual = replace(c, collective_deg=5.)
            self.assertEqual(actual.secondary_case().collective_deg, 8.)
            return dict(case=actual.data(), trim=dict(trials=[]))
        ok = dict(status="eligible", thrust_N=300., power_W=100., torque_Nm=3., tip_mach=.35, reason="")
        for change in (dict(status="review", reason="polar"), dict(tip_mach=.6), dict(thrust_N=301.)):
            with patch("vortex.optimize.trim", side_effect=point), \
                    patch("vortex.optimize.stats", side_effect=[ok.copy(), dict(ok, **change)]):
                check = _compare(pair, report, None, None)
            self.assertEqual(check["status"], "withheld")
            self.assertIn("selected", check["reason"])
            self.assertIsNone(check["saving_percent"])

    def test_bad_match_plans(self):
        for invalid in [None, {}, dict(bounds_deg=[0], tolerance_N=.01),
                        dict(bounds_deg=[3,2], tolerance_N=.01), dict(bounds_deg=[0,2], tolerance_N=0),
                        dict(bounds_deg=[0,2], tolerance_N=300), dict(bounds_deg=[0,2], tolerance_N=True)]:
            with self.assertRaises(ValueError):
                setup(self.case,dict(self.plan,match_thrust=invalid))

    def test_failed_verification_withholds_candidate(self):
        ok = dict(status="eligible", thrust_N=350., torque_Nm=1., tip_mach=.4, power_W=200.)
        bad = dict(ok, status="outside limits", thrust_N=290., reason="min_thrust_N")
        with tempfile.TemporaryDirectory() as temp, patch("vortex.optimize.Run"), \
                patch("vortex.optimize.stats", side_effect=[ok,ok,ok,bad]):
            out = Path(temp)/"search"
            r = optimize(self.case, dict(self.plan, verify_cells_per_radius=12), out=out)
            self.assertEqual(r["verification"]["trial"], 1)
            self.assertIsNone(r["best"])
            self.assertIsNone(r["best_case"])
            self.assertFalse((out/"selected").exists())

    def test_refines_and_rejects_limited_lower_power(self):
        plan = dict(self.plan, budget=14)
        def synthetic(_, c, limits):
            return dict(status="review" if c.rpm == 1200 else "eligible", reason="",
                        thrust_N=350., power_W=1+(c.rpm-1200)**2, torque_Nm=1., tip_mach=.4)
        with patch("vortex.optimize.Run"), patch("vortex.optimize.stats", side_effect=synthetic):
            r = optimize(self.case, plan)
        self.assertEqual(len(set(row["rpm"] for row in r["rows"])), len(r["rows"]))
        self.assertLess(len(r["rows"]), 15)
        self.assertLess(abs(r["best_case"]["rpm"]-1200), 10)
        self.assertNotEqual(r["best_case"]["rpm"], 1200)

    def test_pair_preserves_lower_geometry_and_speed_ratio(self):
        pair = replace(self.case, secondary=dict(spacing_R=.3, rpm_ratio=.9))
        changed = candidate(pair, dict(root_chord_scale=.9, tip_chord_scale=1.1, tip_twist_deg=2.,
                                       rpm=1200., collective_deg=9., spacing_R=.4))
        self.assertEqual(changed.secondary_case().rpm, 1080.)
        self.assertEqual(changed.secondary_case().collective_deg, pair.collective_deg)
        self.assertEqual(changed.secondary_case().sections, pair.sections)
        self.assertAlmostEqual(changed.sections[0][1], .9*pair.sections[0][1])
        self.assertAlmostEqual(changed.sections[-1][1], 1.1*pair.sections[-1][1])
        self.assertEqual(changed.sections[-1][2], 2.)
        self.assertEqual(changed.secondary["spacing_R"], .4)

    def test_invalid_plans(self):
        for change in (dict(budget=True), dict(min_thrust_N=0), dict(verify_cells_per_radius=8),
                       dict(bounds={"rpm":[1000, 1100]}), dict(bounds={"tip_chord_scale":[0, 1]}),
                       dict(bounds={"spacing_R":[.2, .4]}), dict(unknown=None)):
            with self.assertRaises(ValueError):
                setup(self.case, dict(self.plan, **change))
