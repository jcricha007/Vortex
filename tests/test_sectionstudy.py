import csv
import hashlib
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from vortex.polars import PolarGrid
from vortex.sectionstudy import compile_grid, template, plan, coordinates


class SectionStudyTests(unittest.TestCase):
    def setUp(self):
        sections = [dict(index=i,radius=r,sha256=str(i)*64) for i,r in enumerate([.15,1.])]
        self.req = dict(sections=sections,requested_Re=[1000,2000,4000],
                        requested_alpha_deg=[-2,0,2],observed_Re=[1300,3300],
                        observed_alpha_deg=[-1,1],geometry_hash="a"*64)
        self.blank = template(self.req)
        rows = self.blank.splitlines()
        for i,row in enumerate(csv.DictReader(rows),1):
            rows[i] = rows[i][:-1]+str(float(row["alpha_deg"])*.1+int(row["station"]))+",.012"
        self.data = "\n".join(rows)

    def test_station_interpolation(self):
        result = compile_grid(self.req,self.data,"computed","Linear test only")
        self.assertTrue(result["grid"]["source"].startswith("Computed"))
        cl,cd,limited,_ = PolarGrid(result["grid"]).evaluate(.575,1500,0.,1.)
        self.assertAlmostEqual(float(cl),.6)
        self.assertAlmostEqual(float(cd),.012)
        self.assertFalse(limited)
        self.assertEqual(len(result["station_holdouts"]),2)
        self.assertAlmostEqual(result["station_holdouts"][0][0]["cl_mae"],0.)

    def test_gaps_and_mismatches(self):
        for data in [self.blank,self.data.replace("0"*64,"2"*64),
                     "\n".join(self.data.splitlines()[:10]),
                     self.data.replace(",4000,",",3100,"),self.data.replace(",2,",",0.5,")]:
            with self.assertRaises(ValueError):
                compile_grid(self.req,data,"measured","Test")
        with self.assertRaises(ValueError):
            compile_grid(self.req,self.data,"unknown","Test")

    def test_unposed_coordinates(self):
        raw = b"x_mm,y_mm,z_mm\n5,.1,0\n1,0,0\n5,-.1,0\n"
        s = dict(index=0,radius=.5,chord_mm=4.,sha256=hashlib.sha256(raw).hexdigest())
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"cad"/"profiles-xy"/"000.csv"
            p.parent.mkdir(parents=True)
            p.write_bytes(raw)
            out = coordinates(Path(tmp),s)
            np.testing.assert_allclose(np.loadtxt(out.splitlines()[1:]),[[1,.025],[0,0],[1,-.025]])
            p.write_bytes(raw+b" ")
            with self.assertRaises(ValueError):
                coordinates(Path(tmp),s)

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_EXPORT"),"native KATANA CAD")
    def test_native_profile_mapping(self):
        _,req = plan(Path(os.environ["VORTEX_KATANA_EXPORT"]),[Path(os.environ["VORTEX_ANVIL_RUN"])])
        for key in ("thrust_share","torque_share"):
            self.assertAlmostEqual(sum(s[key] for s in req["sections"]),1.)
        for section in req["sections"]:
            coordinates(Path(os.environ["VORTEX_KATANA_EXPORT"]),section)
