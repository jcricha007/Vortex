import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest

from tools.rotating_reference import compare
from vortex.output import csv_text
from vortex.rotating_study import change,gauges,study,template


class StudyTests(unittest.TestCase):
    def setUp(self):
        self.ref = dict(case=SimpleNamespace(rpm=500.,collective_deg=6.,radius_m=1.),pose="pose",
                        inputs_sha256={"case.json":"case"})
        self.stations = [dict(radius_m=r,radial_m=0.,axial_m=-.01*r,tangent_m=0.,pitch_change_deg=.1*r)
                         for r in (.1,.5,1.)]

    def test_pose_and_gauge_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.csv"
            row = dict(template(self.ref)[0],source="Test A",radius_m=.25,reading=-2.4,band=.11)
            path.write_text(csv_text([row]))
            result = gauges(self.ref,self.stations,path)
            self.assertTrue(result[0]["within_band"])
            self.assertAlmostEqual(result[0]["predicted"],-2.5)
            for changes in (dict(pose="other"),dict(rpm=450),dict(channel="strain"),dict(band=-1),
                            dict(reading="nan"),dict(source=""),dict(radius_m=0.),dict(case_sha256="other")):
                path.write_text(csv_text([dict(row,**changes)]))
                with self.assertRaises(ValueError):
                    gauges(self.ref,self.stations,path)

    def test_spanwise_error_even_when_tips_match(self):
        base = dict(stations=self.stations,root_force_N=[45.,0.,0.],peak_over_span=.01)
        self.assertTrue(change(base,base)["passed"])
        other = dict(base,stations=[dict(r) for r in self.stations])
        other["stations"][1]["pitch_change_deg"] += .02
        self.assertFalse(change(base,other)["passed"])
        for levels in ([10,20],[10,20,20],[9,8,20],[10,20,401]):
            with self.assertRaises(ValueError):
                study({},None,levels)

    def test_ecn_holdout(self):
        data = compare()
        self.assertEqual((data["calibration"],data["holdout"]),("66 pre","67 pre"))
        tips = [r for r in data["rows"] if r["divisions"]==128 and r["gauge_m"]==12.65]
        self.assertEqual([r["measured_mm"] for r in tips],[502,102])
        self.assertAlmostEqual(tips[0]["predicted_mm"],503.038,places=2)
        self.assertAlmostEqual(tips[1]["predicted_mm"],93.994,places=2)
