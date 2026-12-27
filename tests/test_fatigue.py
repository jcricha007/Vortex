import json
import unittest

import numpy as np

from vortex.fatigue import equivalent, files, rainflow
from vortex.spectrum import analyze


class FatigueTests(unittest.TestCase):
    def test_full_and_residual_counts(self):
        # Published MathWorks rainflow example, reversal values only.
        cycles = list(rainflow([-2, 1, -3, 5, -1, 3, -4, 4, -2]))
        self.assertEqual([(r, m, w) for _, _, r, m, w in cycles],
                         [(3, -.5, .5), (4, -1, .5), (4, 1, 1.), (8, 1, .5),
                          (9, .5, .5), (8, 0, .5), (6, 1, .5)])
        self.assertEqual(sum(c[4] for c in cycles), 4.)
        self.assertEqual(list(rainflow([1, 1, 1])), [])
        self.assertEqual(list(rainflow([1, 1, 2, 3, 3, 1])),
                         [(1, 4, 2., 2., .5), (4, 5, 2., 2., .5)])
        with self.assertRaises(ValueError):
            list(rainflow([0, np.nan, 1]))

    def test_equivalent_load_range(self):
        data = list(rainflow([1, 5, 1, 5, 1]))
        self.assertAlmostEqual(equivalent(data, 4., 2.), 4.)
        self.assertAlmostEqual(equivalent(data, 2., 8.), 2.)
        self.assertEqual(equivalent([], 5., 1000), 0)
        for slope, cycles in [(0, 5), (1, 0), (float("inf"), 1)]:
            with self.assertRaises(ValueError):
                equivalent(data, slope, cycles)

    def test_inclusive_endpoints_and_startup_exclusion(self):
        history = [dict(time_s=i/8, thrust_N=1, torque_Nm=1, power_W=1,
                        blade_1_root_flap_Nm=(100 if i<8 else [0, 1, 0, -1][i%4]))
                   for i in range(17)]
        stage = dict(history=history, stage=1, thrust_drift=.02, torque_drift=0.,
                     truncated=False, polar_limited=False, blade_passage_Hz=1., encounter_Hz=[])
        wake = dict(steps_per_rev=8, revolutions=2, dt_s=.125, stages=[stage])
        report = analyze(wake)[0]
        data = json.loads(files(wake, report)["root-fatigue.json"])
        channel = data["channels"]["R1_blade_1_root_flap_Nm"]
        self.assertEqual(data["first_index"], 8)
        self.assertEqual(channel["max_range"], 2.)
        self.assertTrue(data["warnings"])
        self.assertEqual(channel["unit"], "N m")
