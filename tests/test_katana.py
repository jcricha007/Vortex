import json
from pathlib import Path
import os
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from vortex.case import Case
from vortex.katana import convert, projection, preview
from vortex.surface import analytic


class ProjectionTests(unittest.TestCase):
    def test_offset_and_precone(self):
        p=SimpleNamespace(loop_spacing_mm=0,span_mm=100,precone_deg=15,root_offset_mm=18,hub_radius_mm=5)
        stations=[SimpleNamespace(radius_fraction=f,chord_mm=12,twist_deg=3) for f in (0,.5,1)]
        radius,root,rows,fraction=projection(p,stations)
        self.assertAlmostEqual(radius,.018+.1*np.cos(np.radians(15)))
        self.assertAlmostEqual(root,.018/radius)
        self.assertAlmostEqual(rows[1][0],fraction(.5))
        self.assertEqual(rows[-1],(1.,.012,3))
        p.loop_spacing_mm=3
        with self.assertRaisesRegex(ValueError,"Loop blades"):
            projection(p,stations)

    def test_pose_and_reinspection(self):
        case=Case.read("examples/hover.json")
        original=analytic(case)
        with patch("vortex.katana.convert",return_value=(case,original,{},None,None)):
            _,report,_,files=preview({})
            self.assertIn("KATANA",report["stages"][0]["source"])
            self.assertIn("katana.json",files)
            with self.assertRaisesRegex(ValueError,"Edited geometry"):
                preview({},current=Case.read("examples/propeller.json"))

    def test_missing_package(self):
        with patch.dict("sys.modules",{"katana_app":None}):
            with self.assertRaisesRegex(ValueError,"katana-root"):
                convert({})


@unittest.skipUnless(os.getenv("VORTEX_KATANA_SAMPLES"),"Set VORTEX_KATANA_SAMPLES for local KATANA")
class KatanaApplicationTests(unittest.TestCase):
    def project(self,name):
        return json.loads((Path(os.environ["VORTEX_KATANA_SAMPLES"])/(name+".katana")).read_text(encoding="utf-8-sig"))

    def test_native_samples(self):
        case,report,_,_=preview(self.project("fpv-tri-blade"))
        self.assertEqual(case.blade_count,3)
        self.assertAlmostEqual(case.radius_m,.06475)
        self.assertTrue(report["stages"][0]["closed_oriented"])
        tail=self.project("tail-rotor")
        with self.assertRaisesRegex(ValueError,"pitch"):
            convert(tail)
        case,_,_,_=preview(tail,7.)
        self.assertAlmostEqual(case.radius_m,.113)
        self.assertAlmostEqual(case.root,.018/.113)
        self.assertEqual(case.sections[-1][2],-3)
        self.assertEqual(case.collective_deg,7)
        with self.assertRaisesRegex(ValueError,"Loop blades"):
            convert(self.project("three-loop"))
        self.assertIsNotNone(convert(self.project("tabulated-fpv-prop"))[0].polar_grid)
