from dataclasses import replace
import math
import unittest
from unittest.mock import patch

from tests.test_physics import HOVER
from vortex.shaft import compare, equivalent, FIELDS, plan
from tools.shaft_study import summarize


HEADER = ",".join(FIELDS)+"\n"
ROW = "a,1.143,2,1,1250,8,0,1.225,62,2,1,5,7854,15\n"


class ShaftTests(unittest.TestCase):
    def test_signed_tare_uncertainty_and_hand(self):
        negative = ROW.replace(",2,1,1250",",2,-1,1250").replace("62,2","-62,-2")
        _,v,issues = plan(replace(HOVER,rotation=-1), HEADER+negative)["a"]
        self.assertFalse(issues)
        self.assertEqual(v["torque_Nm"],-60.)
        self.assertAlmostEqual(v["derived_lo_W"],59*1245*math.pi/30)
        self.assertAlmostEqual(v["derived_hi_W"],61*1255*math.pi/30)
        self.assertTrue(plan(HOVER,HEADER+ROW.replace("62,2","-62,-2"))["a"][2])

    def test_independent_readings_and_no_double_count_of_replicates_as_solves(self):
        with patch("vortex.shaft.Run.solve"), patch("vortex.shaft.stats", return_value=dict(
                status="eligible", reason="", warnings="", torque_Nm=60., power_W=7854.)) as stats:
            r = compare(HOVER, HEADER+ROW+ROW.replace("a,","b,").replace("7854","50"), "fixture")
        self.assertEqual(stats.call_count,1)
        self.assertEqual(r["solves"],1)
        self.assertEqual(len(r["rows"]),6)
        self.assertTrue(all(x["status"]=="review" and x["within_band"] is None for x in r["rows"][3:]))
        self.assertEqual(r["statistics"]["dyno_W"]["in_band"],1)
        self.assertEqual(r["statistics"]["derived_W"]["count"],1)

    def test_quarantine_and_invalid(self):
        r = compare(replace(HOVER,max_steps=1),HEADER+ROW.replace("7854,15",","),"fixture")
        self.assertEqual(r["statistics"],{})
        self.assertEqual(len(r["rows"]),2)
        self.assertIsNone(r["rows"][0]["predicted"])
        for bad in [ROW+ROW,ROW.replace("1.143","1.144"),ROW.replace("7854",""),
                    ROW.replace("62","nan"),ROW.replace("1,5,","1,-5,"),ROW.rstrip()[:-3]]:
            with self.assertRaises(ValueError):
                plan(HOVER, HEADER+bad)
        with self.assertRaises(ValueError):
            plan(replace(HOVER,secondary={"spacing_R":.3}), HEADER+ROW)

    def test_cp_at_reference_density_and_matched_scores(self):
        c = replace(HOVER,rotation=-1)
        q = equivalent(.04,1250,c)
        self.assertAlmostEqual(q["prop_CQ"],.04/(2*math.pi))
        self.assertAlmostEqual(q["shaft_W"], -q["signed_Nm"]*c.omega)
        obs = [dict(table="tunnel", sample=1, rpm=1250, model=m, J=.1, quantity="prop_CP",
                    measured=.04, predicted=.03, status="review" if m=="generic" else "compared",
                    section_limits="", flagged_torque_share=None) for m in ("generic","camber","computed")]
        points, scores = summarize(obs,c)
        self.assertFalse(any(x["common"] for x in points))
        self.assertEqual(sum(s["count"] for s in scores),2)
        self.assertGreater(points[1]["error_signed_Nm"],0)
        obs[0]["rpm"]+=1
        with self.assertRaises(ValueError):
            summarize(obs,c)
