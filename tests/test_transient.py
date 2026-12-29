from copy import deepcopy
from dataclasses import replace
import json
from pathlib import Path
import unittest

from vortex.case import Case
from vortex.transient import _deficit,inputs,replay,simulate


class TransientTests(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/propeller.json")
        self.drive = json.loads(Path("examples/drive.json").read_text())
        self.schedule = json.loads(Path("examples/schedule.json").read_text())
        self.commands = []
        for i,(point,speed,pitch) in enumerate(zip(self.schedule["conditions"],[4550,4800,4550],[.4,.9,.5]),1):
            point["duration_s"] = .045
            self.commands.append(dict(trial=i,condition=i,status="eligible",rpm=speed,collective_deg=pitch,
                                      axial_m_s=point["axial_m_s"],density_kg_m3=point["density_kg_m3"],
                                      required_N=point["thrust_N"],duration_s=.045,cells_per_radius=20,upper_Wh=.02))
        self.report = dict(schema="vortex.schedule/1",case=self.case.data(),plan=self.schedule,
                           search_trials=[1,2,3],verification=deepcopy(self.commands),
                           selected=self.commands,status="selected")

    def test_work_and_rate_limits(self):
        r = replay(self.report,self.drive)
        self.assertAlmostEqual(r["duration_s"],.135)
        self.assertAlmostEqual(r["balance_error_J"],0,places=7)
        self.assertGreater(r["saturated_s"],0)
        self.assertTrue(r["segments"][0]["achieved"])
        self.assertFalse(r["segments"][1]["achieved"])
        for a,b in zip(r["trace"],r["trace"][1:]):
            dt = b["interval_s"]
            self.assertLessEqual(abs(a["collective_deg"]-b["collective_deg"]),15*dt+1e-9)
            self.assertLessEqual(abs(a["rpm"]-b["rpm"]),2200*dt+1e-9)
            if dt:
                self.assertTrue(-.04<=b["drive_Nm"]<=.1)
        self.assertAlmostEqual(_deficit(1.,-1.,2.),.5)

    def test_reverse_rotation_and_time_refinement(self):
        a = simulate(self.case,self.commands,self.drive)
        b = simulate(replace(self.case,rotation=-1),self.commands,self.drive)
        self.assertAlmostEqual(a["drive_Wh"],b["drive_Wh"])
        fine = simulate(self.case,self.commands,dict(self.drive,step_s=.0005))
        self.assertAlmostEqual(fine["drive_Wh"],a["drive_Wh"],places=6)

    def test_reject_stale_and_malformed(self):
        for edit in (dict(step_s=0),dict(brake_Nm=-1),dict(step_s=.2),dict(extra=3)):
            with self.assertRaises(ValueError):
                replay(self.report,{**self.drive,**edit})
        for edit in (dict(status="withheld"),dict(elastic=True),dict(selected=[])):
            with self.assertRaises(ValueError):
                inputs({**self.report,**edit})
        self.report["selected"][1]["rpm"] = 5050
        with self.assertRaises(ValueError):
            inputs(self.report)
