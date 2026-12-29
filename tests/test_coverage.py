import json
import unittest
from dataclasses import replace

from vortex.case import Case
from vortex.coverage import assess
from vortex.output import records
from vortex.solver import Run


class CoverageTests(unittest.TestCase):
    def setUp(self):
        self.rotor = Case.read("examples/hover.json")
        self.rings = dict(r_over_R=[.25, .6, .9], Re=[4500., 120000., 200000.], mach=[.2, .21, .49],
                          alpha_deg=[1., 3., 7.], dT_N=[-1., 8., 1.], dQ_Nm=[-2., 2., 6.],
                          polar_limited=[True, False, True], polar_confidence=[-1., -1., -1.])

    def test_simultaneous_limits_count_once_and_no_signed_cancellation(self):
        grid = [(r,re,m,a,.1,.01) for r in (.3,.8) for re in (10000,250000)
                for m in (0,.3) for a in (-5,5)]
        case = replace(self.rotor, polar_grid=dict(source="test", rows=grid))
        result = assess(case,[dict(rings=self.rings)],True)
        first = result["stages"][0]
        self.assertEqual(first["flagged"], 2)
        self.assertEqual(first["reasons"], dict(r_over_R_low=1, Re_low=1, r_over_R_high=1, mach_high=1, alpha_deg_high=1))
        self.assertAlmostEqual(first["thrust_share"], .2)
        self.assertAlmostEqual(first["torque_share"], .8)
        self.assertEqual(first["below_Re"]["10000"],dict(strips=1,thrust_share=.1,torque_share=.2))
        self.assertLess(first["requested_grid"]["reynolds"][0], 4500.)
        self.assertGreater(first["requested_grid"]["reynolds"][-1], 200000.)

    def test_no_invented_re_coverage(self):
        grid = dict(source="test", rows=[(0, 1, 0, a, .1, .01, .7) for a in (-10,10)])
        case = replace(self.rotor, polar_grid=grid)
        rings = dict(self.rings, polar_limited=[False]*3, polar_confidence=[.7]*3, dT_N=[0.]*3)
        first = assess(case,[dict(rings=rings)],True)["stages"][0]
        self.assertEqual(first["constant_axes"], ["r_over_R", "Re", "mach"])
        self.assertEqual(first["reasons"], {"low_confidence":3})
        self.assertIsNone(first["thrust_share"])

    def test_generic_and_unsettled_exports(self):
        self.assertEqual(assess(self.rotor,[dict(rings=self.rings)],True)["stages"][0]["reasons"], {"lift_cap":2})
        files = records(Run(replace(Case.read("examples/coaxial.json"), max_steps=1)).solve())
        report = json.loads(files["polar-coverage.json"])
        self.assertFalse(report["converged"])
        self.assertEqual(len(report["stages"]), 2)
        self.assertEqual(len(files["polar-strips.csv"].splitlines()), len(report["strips"])+1)
