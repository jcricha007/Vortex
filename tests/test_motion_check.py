from pathlib import Path
import unittest

import numpy as np

from vortex.motion_check import check
from vortex.observations import samples


HEADER = "point,azimuth_deg,r_over_R,flap_deg,induced_m_s\n"


class MotionCheckTests(unittest.TestCase):
    def test_compare_to_refitting_each_subset(self):
        text = Path("examples/c8534-approx.csv").read_text(encoding="utf-8")
        data,_ = samples(text)["C8534"]
        t = np.array([key[0] for key in data])
        y = np.array(list(data.values()))
        result = check(text)
        self.assertEqual(len(result["holdout"]),96)
        for k,row in enumerate(result["summary"],1):
            x = np.column_stack([np.ones_like(t)]+[f(n*t) for n in range(1,k+1) for f in (np.cos,np.sin)])
            manual = []
            for i in range(len(t)):
                keep = np.arange(len(t))!=i
                manual.append(x[i]@np.linalg.lstsq(x[keep],y[keep],rcond=None)[0])
            fitted = [r["held_out"] for r in result["holdout"] if r["order"]==k]
            np.testing.assert_allclose(fitted,manual,atol=1e-12)
            self.assertAlmostEqual(row["holdout_rms"],np.sqrt(np.mean((manual-y)**2)))
        self.assertAlmostEqual(result["summary"][0]["holdout_rms"],.86755,places=5)
        self.assertLess(result["summary"][2]["holdout_rms"],.16)

    def test_disk_plane_and_point_isolation(self):
        text = HEADER+"A,0,0,,3\nA,0,1,,4\nA,90,1,,5\nA,180,1,,2\nA,270,1,,1\nB,90,,3,\n"
        result = check(text,2)
        self.assertEqual(len(result["summary"]),3)
        self.assertEqual(result["summary"][0]["channel"],"induced_m_s")
        self.assertEqual(len(result["holdout"]),5)
        np.testing.assert_allclose(result["models"][0]["coefficients"],[3,1,2])
        self.assertAlmostEqual(result["summary"][0]["holdout_max"],0.)
        self.assertIsNone(result["summary"][1]["holdout_rms"])

    def test_missing_direction_after_omission(self):
        text = HEADER+"A,0,0,,3\nA,0,1,,4\nA,180,1,,2\nA,90,1,,5\n"
        result = check(text)
        self.assertEqual(result["holdout"],[])
        self.assertIn("individual samples",result["summary"][0]["reason"])

    def test_bad_coverage_and_aliased_angles(self):
        result = check(HEADER+"A,0,,3,\nA,1,,4,\nA,2,,5,\nA,3,,5,\n")
        self.assertTrue(all(r["status"]=="withheld" for r in result["summary"]))
        with self.assertRaisesRegex(ValueError,"Repeated"):
            check(HEADER+"A,0,,1,\nA,360,,2,\n")
        for order in (True,0,7):
            with self.assertRaises(ValueError):
                check(HEADER,order)
