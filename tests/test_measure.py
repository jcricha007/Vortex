import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.case import Case
from vortex.measure import HOVER, compare, plan


class MeasurementTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read("examples/hover.json"), cells_per_radius=8)
        self.example = HOVER.read_text(encoding="utf-8")
        self.header, self.first = self.example.splitlines()[:2]

    def test_hover_and_reference_guard(self):
        result = compare(self.case,self.example,"hover")
        self.assertEqual(result["statistics"]["CT"]["count"],3)
        self.assertAlmostEqual(result["rows"][1]["predicted"],.00487342,places=7)
        self.assertGreater(result["statistics"]["CT"]["rmse"],0)
        self.assertTrue(all(row["within_band"] is None for row in result["rows"]))
        with self.assertRaisesRegex(ValueError,"planform"):
            compare(replace(self.case,root_cutout=.2),self.example,"hover")

    def test_signed_torque_repeats_and_zero(self):
        text = self.header+"\n"+"\n".join(self.first.replace("CT,0.00213,",v)
              for v in ("torque_Nm,-8,1","torque_Nm,0,2","thrust_N,92,3"))
        with patch("vortex.measure.Run.solve",return_value={"summary":{
                "torque_Nm":-7, "thrust_N":88, "converged":True},"warnings":["example"]}) as solve:
            doc = compare(self.case,text,"bench")
        self.assertEqual(solve.call_count,1)
        self.assertEqual(doc["statistics"]["torque_Nm"]["in_band"],1)
        self.assertEqual(doc["rows"][0]["bias_pct"],12.5)
        self.assertIsNone(doc["rows"][1]["bias_pct"])
        self.assertEqual(doc["statistics"]["thrust_N"]["bias"],-4)

    def test_unsettled_and_invalid(self):
        text=self.header+"\n"+self.first
        doc=compare(replace(self.case,max_steps=1),text,"stand")
        self.assertEqual(doc["statistics"],{})
        self.assertEqual(doc["rows"][0]["status"],"unsettled")
        for bad in (text.replace("1.143","1.15"),text+"-1",text.replace("CT,","wrong,"),
                    text.replace("1250","nan"),text.replace("rpm","measured"),self.header):
            with self.assertRaises(ValueError):
                plan(self.case,bad)

    def test_pair_conditions(self):
        case=Case.read("examples/coaxial.json")
        with self.assertRaises(ValueError):
            plan(case,self.example)
        text=self.header+",spacing_R,secondary_blades,secondary_rotation,secondary_rpm,secondary_collective_deg\n"
        _,args=plan(case,text+self.first+",.35,2,-1,1190,6")[0]
        c=replace(case,**args)
        self.assertEqual(c.secondary_case().rpm,1190)
        self.assertEqual(c.secondary_case().collective_deg,6)
