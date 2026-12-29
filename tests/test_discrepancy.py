from dataclasses import replace
from pathlib import Path
import unittest

from vortex.case import Case
from vortex.discrepancy import datum, refinement


class Diagnostics(unittest.TestCase):
    def test_common_hypotheses(self):
        case = Case.read("examples/robin.json")
        text = "\n".join(Path("examples/robin.csv").read_text().splitlines()[:3])
        out = datum(case,text,samples=24)
        self.assertTrue(out["common_indices"])
        self.assertEqual(out["rows"][0]["tip_twist_deg"],-2.)
        for row,r in zip(out["rows"],out["runs"]):
            common = [r["rows"][i] for i in out["common_indices"]]
            self.assertTrue(all(x["status"]=="compared" for x in common))
            self.assertAlmostEqual(sum(x["error"] for x in common)/len(common),row["common_bias"])
        with self.assertRaises(ValueError):
            datum(case,text,(.5,.5))

    def test_refinement_retains_rejected_points(self):
        case = replace(Case.read("examples/hover.json"),max_steps=1,
                       polar_grid=dict(source="test",rows=[[0.,1e5,0.,x,-.1,.01,.5] for x in (-20.,20.)]))
        report = refinement(case,[8,10])
        self.assertEqual(len(report["rows"]),4)
        self.assertEqual(report["rows"][0]["status"],"unsettled")
        self.assertGreater(report["rows"][0]["negative_still_Cl"],0)
        self.assertEqual(report["rows"][1]["negative_still_Cl"],0)
        self.assertTrue(all(x["model"]=="generic" or x["polar_confidence"]==.5 for x in report["strips"]))
        with self.assertRaises(ValueError):
            refinement(case,[8,8])
