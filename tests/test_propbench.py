import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from unittest.mock import patch

from vortex.case import Case
from vortex.propbench import geometry, compare, coefficients, paired, with_profiles, _reference
from vortex.polars import Sections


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

    def test_spanwise_camber_separate_from_pitch(self):
        c = replace(self.case, zero_lift_deg=[[.3,-6],[.9,-2]])
        self.assertEqual(c.sections, self.case.sections)
        self.assertEqual(Case.parse(c.data()), c)
        cl, cd, cap, _ = Sections(c).evaluate(np.array([.2,.6,1.]), .01, 50., 0.)
        np.testing.assert_allclose(cl, np.deg2rad([6.,4.,2.])*2*np.pi)
        np.testing.assert_allclose(cd, .012+.018*cl**2)
        self.assertFalse(cap.any())
        with self.assertRaisesRegex(ValueError, "generic"):
            replace(c, polar=[[-5.,0.,.01],[1.,1.,.02]])
        for curve in [[], [[.4,0],[.4,1]], [[.5,float("nan")]], [[2.,0.]]]:
            with self.assertRaises(ValueError):
                replace(self.case, zero_lift_deg=curve)

    def test_lednicer_and_selig_agree(self):
        with TemporaryDirectory() as tmp:
            dat = Path(tmp)/"a.dat"
            dat.write_text("A\n4. 4.\n0 0\n.25 .1\n.8 .06\n1 0\n\n0 0\n.25 -.04\n.8 0\n1 0")
            a = with_profiles(self.case, [(.4,dat)])
            dat.write_text("A\n1 0\n.8 .06\n.25 .1\n0 0\n.25 -.04\n.8 0\n1 0")
            b = with_profiles(self.case, [(.4,dat)])
            self.assertEqual(a.zero_lift_deg, b.zero_lift_deg)
            self.assertLess(a.zero_lift_deg[0][1], 0)
            self.assertNotEqual(a.source_notes, b.source_notes)
            dat.write_text("A\n4 4\n0 0")
            with self.assertRaisesRegex(ValueError, "counts"):
                with_profiles(self.case, [(.4,dat)])

    def test_annular_quarantine(self):
        for valid, capped in [(False,False),(True,True)]:
            ref = dict(valid=valid, polar_limited=capped)
            self.assertFalse(_reference(dict(reference=ref),self.case,.1)[0])
        ref = dict(valid=True, polar_limited=False, torque_Nm=.01, thrust_N=2.)
        values, state = _reference(dict(reference=ref),self.case,.1)
        self.assertEqual(state, "available")
        self.assertAlmostEqual(values["eta"], .1*values["prop_CT"]/values["prop_CP"])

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
        common = paired(report,report)
        self.assertEqual(common["samples"], [1,2])
        with patch("vortex.propbench.stats", return_value=dict(status="review", reason="limit", warnings="cap")):
            report = compare(self.case, raw, "limited")
        self.assertFalse(report["statistics"])
        self.assertFalse(paired(report,report)["samples"])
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
