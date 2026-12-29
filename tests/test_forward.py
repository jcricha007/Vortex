import unittest
from dataclasses import replace

from vortex.case import Case
from vortex.forward import HEADER, compare


def csv(*rows):
    return "\n".join([",".join(HEADER),*rows])


class ForwardTests(unittest.TestCase):
    def setUp(self):
        self.c = Case.read("examples/hover.json")

    def test_pitch_replay_and_uncertainty(self):
        report = compare(self.c,csv("a,1250,2,0,8,0,0,Mx_Nm,-18,1,",
                                    "a,1250,2,0,8,0,0,My_Nm,0,0.1,",
                                    "a,1250,2,0,8,0,0,thrust_N,640,5,"),"fixture")
        self.assertEqual(len(report["points"]),1)
        x,y,t = report["rows"]
        self.assertTrue(x["within_band"])
        self.assertIsNone(y["bias_pct"])
        self.assertFalse(t["within_band"])
        self.assertEqual(report["statistics"]["Mx_Nm"]["count"],1)

    def test_phase_wrap_and_rotation(self):
        data = csv(*[f"p,1250,2,0,8,0,0,blade_thrust_N,300,,{a}" for a in [0,360,90,270]])
        a,b = [compare(replace(self.c,phase_deg=10,rotation=direction),data,"phase",72)["rows"]
               for direction in [1,-1]]
        self.assertAlmostEqual(a[0]["predicted"],a[1]["predicted"])
        self.assertAlmostEqual(a[2]["predicted"],b[3]["predicted"])
        self.assertGreater(a[2]["predicted"],a[3]["predicted"])

    def test_no_silent_failures(self):
        result = compare(self.c,csv("bad,1250,90,0,8,0,0,CT,.001,,",
                                    "limit,1250,10,0,8,0,0,CT,.001,,"),"check")
        self.assertEqual([r["status"] for r in result["rows"]],["failed","review"])
        self.assertIsNone(result["rows"][0]["predicted"])
        self.assertFalse(result["statistics"])
        for row in ["a,1250,5,0,8,0,0,CT,0,,1", "a,1250,1,0,8,0,0,root_flap_Nm,0,,",
                    "a,1250,2,0,8,0,0,CT,nan,,","a,1250,2,0,8,0,0,CT,0,-1,"]:
            with self.assertRaises(ValueError):
                compare(self.c,csv(row),"invalid")

    def test_robin(self):
        from pathlib import Path
        c = Case.read("examples/robin.json")
        data = Path("examples/robin.csv").read_text()
        r = compare(c,data,"ROBIN")
        self.assertAlmostEqual(r["points"]["ROBIN-0151"]["summary"]["advance_ratio"],.151,places=3)
        self.assertAlmostEqual(r["rows"][1]["predicted"],.0110854,places=6)
        self.assertGreater(r["rows"][1]["bias_pct"],70.)
        self.assertTrue(r["points"]["ROBIN-0151"]["warnings"])
