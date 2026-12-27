import csv
import json
import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.case import Case
from vortex.output import records
from vortex.trim import trim


class BalanceTests(unittest.TestCase):
    def setUp(self):
        self.pair = replace(Case.read("examples/coaxial.json"), cells_per_radius=8)
        self.settings = dict(control="both_collectives", thrust_N=800, torque_Nm=0,
                             thrust_tol_N=1, torque_tol_Nm=.1, r1_low=4, r1_high=12,
                             r2_low=4, r2_high=14)

    def test_real_pair(self):
        calls = []
        result = trim(self.pair, self.settings, lambda i,x,k: calls.append((i,x)) if k == 0 else None)
        s = result["summary"]
        self.assertTrue(s["converged"])
        self.assertLessEqual(abs(s["thrust_N"] - 800), 1)
        self.assertLessEqual(abs(s["torque_Nm"]), .1)
        data = records(result)
        report = json.loads(data["trim.json"])
        self.assertEqual(report["initial_case"], json.loads(json.dumps(self.pair.data())))
        self.assertEqual(report["settings"], self.settings)
        self.assertEqual(report["setting"], [result["case"]["collective_deg"],
                                              result["case"]["secondary"]["collective_deg"]])
        history = list(csv.DictReader(data["trim.csv"].splitlines()))
        self.assertEqual(calls[-1], (len(history), report["setting"]))
        self.assertTrue(1 < len(history) <= 24)
        self.assertNotIn("collective_deg", self.pair.secondary)

    def test_invalid_before_first_solve(self):
        with patch("vortex.balance.Run") as solver:
            for changes in (dict(r2_high=3), dict(r1_low=-3), dict(thrust_N=0),
                            dict(torque_tol_Nm=0), dict(thrust_tol_N=True), dict(extra=0)):
                with self.assertRaises(ValueError):
                    trim(self.pair, dict(self.settings, **changes))
            for secondary in (None, dict(enabled=False, spacing_R=.3), dict(rotation=1, spacing_R=.3)):
                with self.assertRaisesRegex(ValueError, "counter-rotating"):
                    trim(replace(self.pair, secondary=secondary), self.settings)
            solver.assert_not_called()

    def test_failure_modes(self):
        with self.assertRaisesRegex(ValueError, "step limit"):
            trim(replace(self.pair, max_steps=1), self.settings)
        s = dict(thrust_N=700, torque_Nm=2, shaft_power_W=100, steps=3, converged=True)
        with patch("vortex.balance.Run.solve", return_value={"summary":s}):
            with self.assertRaisesRegex(ValueError, "ill-conditioned"):
                trim(self.pair, self.settings)
        with patch("vortex.balance.Run.solve", return_value={
                "summary":dict(s, thrust_N=800, torque_Nm=0), "stages":[{"summary":s},
                    {"summary":dict(s, shaft_power_W=-1)}]}):
            with self.assertRaisesRegex(ValueError, "positive thrust"):
                trim(self.pair, self.settings)

    def test_unreachable_target_stays_bounded(self):
        samples = []

        def linear(run, *_):
            x, y = run.case.collective_deg, run.case.secondary_case().collective_deg
            samples.append((x, y))
            return {"summary":dict(thrust_N=x+y, torque_Nm=x-y, steps=1,
                                   shaft_power_W=20, converged=True)}

        with patch("vortex.balance.Run.solve", linear):
            with self.assertRaisesRegex(ValueError, "stalled"):
                trim(self.pair, self.settings)
        self.assertTrue(all(4 <= x <= 12 and 4 <= y <= 14 for x,y in samples))
        self.assertEqual(len(set(samples)), len(samples))
