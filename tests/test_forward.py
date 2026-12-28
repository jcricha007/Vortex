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
        self.assertEqual(len(r["points"]),12)
        self.assertEqual(r["statistics"]["CT_per_sigma"]["count"],8)
        self.assertEqual([row["status"] for row in r["rows"]],["compared"]*8+["review"]+["failed"]*3)
        self.assertTrue(all(row["predicted"] is None and "Mach" in row["warnings"]
                            for row in r["rows"][-3:]))
        self.assertEqual(r["rows"][4]["measured"],.0649)
        self.assertEqual(r["rows"][7]["measured"],.0656)
        self.assertAlmostEqual(r["points"]["ROBIN-051-mid"]["summary"]["freestream_advance_ratio"],.051)
        s = r["points"]["ROBIN-151-mid"]["summary"]
        self.assertAlmostEqual(s["freestream_advance_ratio"],.151)
        self.assertLess(s["advance_ratio"],s["freestream_advance_ratio"])
        self.assertAlmostEqual(s["CT"],.0110857,places=6)
        self.assertGreater(r["rows"][7]["bias_pct"],70.)

    def test_pitch_sensitivity(self):
        from pathlib import Path
        c = Case.read("examples/robin.json")
        lines = Path("examples/robin.csv").read_text().splitlines()
        data = csv(lines[5],lines[8],lines[9],lines[-1])
        ref = compare(c,data,"nominal")
        r = compare(c,data,"perturbed",control_error_deg=.5)
        self.assertEqual(ref["statistics"],r["statistics"])
        self.assertEqual([row["corner_count"] for row in r["rows"]],[8,6,0,0])
        self.assertAlmostEqual(r["rows"][0]["corner_min"],.10409,places=5)
        self.assertAlmostEqual(r["rows"][1]["corner_max"],.12050,places=5)
        self.assertIsNone(r["rows"][2]["corner_min"])
        self.assertEqual(r["points"]["ROBIN-232-high"]["control_corners"],[])
        corners = r["points"]["ROBIN-151-mid"]["control_corners"]
        self.assertEqual(sum(p["status"]=="review" for p in corners),2)

    def test_pitch_sensitivity_channels(self):
        from unittest.mock import patch
        from vortex.forward import _replay
        data = csv("a,1250,2,0,8,0,0,Mx_Nm,-18,1,",
                   "a,1250,2,0,8,0,0,blade_thrust_N,300,,90")
        with patch("vortex.forward._replay",wraps=_replay) as run:
            rows = compare(self.c,data,"channels",24,control_error_deg=.1)["rows"]
            self.assertEqual(run.call_count,9)
        for row in rows:
            self.assertEqual(row["corner_count"],8)
            self.assertLess(row["corner_min"],row["predicted"])
            self.assertGreater(row["corner_max"],row["predicted"])
        for invalid in [-1,True,float("nan"),61]:
            with self.assertRaises(ValueError):
                compare(self.c,data,"invalid",control_error_deg=invalid)
        out = compare(self.c,data,"invalid pitch",24,control_error_deg=60.)
        self.assertEqual(out["rows"][0]["corner_count"],0)
        self.assertIsNone(out["rows"][0]["corner_max"])
