import csv
import json
import math
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from tests.test_physics import HOVER
from tools.stiffness_study import checks
from vortex.output import csv_text
from vortex.stiffness import (compare, fixture, template, readings, response,
                              identify_flexure, flexibility_weights)


class StiffnessTests(unittest.TestCase):
    def setUp(self):
        self.spec = json.loads(Path("examples/static-blade.json").read_bytes())
        self.spec["clamp_m"] = HOVER.radius_m*HOVER.root
        self.receipt = dict(cad_pose_hash="a"*64)

    def test_fit_and_holdout(self):
        fit = identify_flexure([(1.,1.,2.,.001)],[])
        self.assertAlmostEqual(fit["EI_Nm2"][0],2/.003)
        np.testing.assert_allclose(flexibility_weights(1.,2.,[.2,.7]).sum(),5/6)
        for samples in [[(1.,1.,2.,1.)],[(1.,1.,2.,1.),(1.,1.,4.,2.)],
                        [(1.,1.,2.,1.),(1.,2.,2.,-1.)]]:
            with self.assertRaises(ValueError):
                identify_flexure(samples,[.5])
        r = checks()
        self.assertLess(max(abs(x["error_mm"]) for x in r["glass"]),.0001)
        self.assertEqual(sum(x["role"]=="other specimen" for x in r["blades"]),8)
        self.assertFalse(any(x["role"]=="calibration" and x["blade"]!="66 pre" for x in r["blades"]))
        self.assertFalse(any(x["blade"]=="67 post" and x["gauge_m"]==12.65 for x in r["blades"]))

    def test_transfer_and_limits(self):
        records = list(csv.DictReader(template(HOVER,self.receipt,self.spec).splitlines()))
        twist = records[-1]
        twist.update(load=.1,measured=.002,band=.001)
        data = (HOVER,self.receipt,None,None)
        with patch("vortex.stiffness.fixture",return_value=data):
            out = compare(None,self.spec,csv_text([twist]),"fixture")
            row = out["rows"][0]
            self.assertGreater(row["inferred_reference_GJ_Nm2"],0.)
            twist["measured"]=8.
            row=compare(None,self.spec,csv_text([twist]),"test")["rows"][0]
            self.assertEqual(row["status"],"review")
            self.assertIsNone(row["inferred_reference_GJ_Nm2"])
        for bad in [dict(twist,pose_sha256="x"),dict(twist,load=0.),dict(twist,gauge_radius_m=-1.),
                    dict(twist,measured=""),dict(twist,band=-1)]:
            with self.assertRaises(ValueError):
                readings(csv_text([bad]),HOVER,"a"*64,self.spec)

    def test_pure_torque_gauge_inboard_and_outboard(self):
        cfg=self.spec["elastic"]
        c=HOVER
        span = c.radius_m-self.spec["clamp_m"]
        row = dict(channel="twist_deg",load_radius_m=c.radius_m-span/2,gauge_radius_m=c.radius_m,load=1.)
        for gauge_factor in (1.,.25):
            row["gauge_radius_m"] = self.spec["clamp_m"]+span*gauge_factor
            val,_ = response((c,None,None,None),self.spec,row,32)
            gj = cfg["reference_GJ_Nm2"]*(c.sections[0][1]/cfg["reference_chord_m"])**4
            self.assertAlmostEqual(val,math.degrees(span*min(.5,gauge_factor)/gj))

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_EXPORT"),"native KATANA fixture")
    def test_native_template_and_equilibrium(self):
        folder = Path(os.environ["VORTEX_KATANA_EXPORT"])
        self.spec["clamp_m"]=0.
        c,receipt,*_=fixture(folder,self.spec)
        rows=list(csv.DictReader(template(c,receipt,self.spec).splitlines()))
        for row in rows:
            row["load"]=.002 if row["channel"]=="twist_deg" else 1.
        report=compare(folder,self.spec,csv_text(rows),"numerical test")
        self.assertFalse(report["statistics"])
        self.assertTrue(all(r["status"]=="prediction" for r in report["rows"]))
        self.assertAlmostEqual(report["rows"][2]["predicted"],math.degrees(c.radius_m/1000),places=6)
