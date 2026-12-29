from dataclasses import replace
from pathlib import Path
import unittest
from vortex.case import Case
from vortex.output import csv_text
from vortex.sectiontest import compare,reduce_balance,balance_template,BALANCE
from vortex.sectionstudy import compile_grid


class SectionTests(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/propeller.json")
        self.data = Path("examples/naca0012-low-re.csv").read_text()
        self.request = dict(schema="vortex.section-study/1",geometry_hash="b"*64,
                            requested_Re=[1000,2000],requested_alpha_deg=[0,5],
                            observed_Re=[1000,2000],observed_alpha_deg=[0,5],
                            sections=[dict(index=i,sha256=str(i)*64,radius=r) for i,r in enumerate([.2,1.])])
        self.rows = [dict(zip(BALANCE,[f"{i}-{v}-{a}-{j}",i,str(i)*64,v*1000,a,.01,.2,v,1.,1e-5,
                                            .01+.001*v**2*(a*.1+j),.02+.001*v**2*.03,.01,.02]))
                     for i in (0,1) for v in (1,2) for a in (0,5) for j in (0,.01)]

    def test_sparse(self):
        r = compare(self.case,.81,self.data)
        self.assertEqual(len(r["rows"]),7)
        self.assertAlmostEqual(r["rows"][1]["error"],-.026)
        polar = [[-1,-.1,.03],[1,.1,.03]]
        r = compare(replace(self.case,polar=polar),.81,self.data)
        self.assertEqual(r["rows"][-1]["status"],"review")
        self.assertIsNone(r["rows"][-1]["error"])

    def test_reduce_and_import(self):
        blank = balance_template(self.request).splitlines()
        self.assertEqual(len(blank),9)
        self.assertEqual(blank[0].split(","),BALANCE)
        r = reduce_balance(self.request,csv_text(self.rows),"Test rig")
        self.assertFalse(r["missing"])
        self.assertAlmostEqual(r["repeatability"][0]["cl_sd"],.01/2**.5)
        g = compile_grid(self.request,csv_text(r["polars"]),"measured","Fixture")
        self.assertAlmostEqual(g["grid"]["rows"][1][4],.505)
        self.assertAlmostEqual(g["grid"]["rows"][1][5],.03)
        r = reduce_balance(self.request,csv_text(self.rows[:1]),"Fixture")
        self.assertEqual(len(r["missing"]),7)
        self.assertIsNone(r["repeatability"][0]["cd_sd"])

    def test_wrong_conditions(self):
        for key,value in [("speed_m_s",1.2),("profile_sha256","?"),("drag_N",0.),
                          ("lift_N",float("nan")),("run",self.rows[1]["run"]),("span_m",.3)]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                reduce_balance(self.request,csv_text([{**self.rows[0],key:value},*self.rows[1:]]),"fixture")
