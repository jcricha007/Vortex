import unittest
from unittest.mock import patch

from vortex.case import Case
from vortex.propbench import geometry, compare, coefficients


class PropellerTests(unittest.TestCase):
    def setUp(self):
        self.text = "\ufeffr/R c/R beta\n.2 .12 20\n.65 .1 12\n1 .04 7"
        self.case = geometry(self.text, .254, 2, cells=8)

    def test_geometry_conventions(self):
        self.assertEqual(self.case.radius_m, .127)
        span, chord, pitch = self.case.sections[1]
        self.assertEqual((span, pitch), (.65, 12))
        self.assertAlmostEqual(chord, .0127)
        self.assertEqual(self.case.root, .2)
        self.assertEqual(self.case.collective_deg, 0)
        with self.assertRaises(ValueError):
            geometry(self.text.replace("c/R", "c/D"), .254, 2)

    def test_coefficient_normalization(self):
        result = coefficients(dict(thrust_N=10., shaft_power_W=50.), 600, 1., 1., .25)
        self.assertEqual(result, dict(prop_CT=.1, prop_CP=.05, eta=.5))

    def test_tunnel_speed_and_exclusions(self):
        text = "J CT CP eta\n.125 .08 .04 .25\n.72 -.02 .02 -.72"
        report = compare(self.case, text, "test", 4800)
        self.assertEqual(report["solves"], 1)
        self.assertAlmostEqual(report["rows"][0]["axial_m_s"], 2.54)
        self.assertEqual(report["rows"][3]["status"], "excluded")
        self.assertIsNone(report["rows"][3]["predicted"])
        self.assertEqual(list(report["statistics"]), ["prop_CT", "prop_CP", "eta"])

    def test_cache_and_review(self):
        raw = "RPM CT CP\n4200 .1 .04\n4200 .11 .045"
        report = compare(self.case, raw, "repeated")
        self.assertEqual(report["solves"], 1)
        self.assertEqual(len(report["rows"]), 4)
        with patch("vortex.propbench.stats", return_value=dict(status="review", reason="limit", warnings="cap")):
            report = compare(self.case, raw, "limited")
        self.assertFalse(report["statistics"])
        self.assertEqual(report["rows"][0]["status"], "review")
        self.assertIsNotNone(report["rows"][0]["predicted"])

    def test_guard_before_first_solve(self):
        with patch("vortex.propbench.Run") as run:
            for table, rpm in [("RPM CT CP\n4200 .1 .04", 4900),
                               ("J CT CP eta\n.4 .1 .04 .5", None),
                               ("J CT CP eta\n.4 .1 .04 .5\n-.1 .1 .04 .5", 4900),
                               ("RPM CT CP\n4800 .1 .04\n-1 .1 .04", None),
                               ("RPM CT CP\n4800 nan .04", None)]:
                with self.assertRaises(ValueError):
                    compare(self.case, table, "invalid", rpm)
            with self.assertRaisesRegex(ValueError, "one rotor"):
                compare(Case.read("examples/coaxial.json"), "RPM CT CP\n4800 .1 .04", "pair")
            run.assert_not_called()
