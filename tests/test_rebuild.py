from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from vortex.katana import convert
from vortex.optimize import candidate,GEOMETRY
from vortex.rebuild import rebuild,recheck


class InputTests(unittest.TestCase):
    def test_native_report_required(self):
        with self.assertRaisesRegex(ValueError,"KATANA-backed"):
            rebuild({},{"schema":"vortex.design/1","geometry_hash":None},1)

    def test_no_clobber(self):
        with TemporaryDirectory() as tmp,self.assertRaisesRegex(ValueError,"fresh"):
            recheck(None,None,1,Path(tmp))


@unittest.skipUnless(os.getenv("VORTEX_KATANA_SAMPLES"),"Set VORTEX_KATANA_SAMPLES for local KATANA")
class NativeRebuildTests(unittest.TestCase):
    def setUp(self):
        source = Path(os.environ["VORTEX_KATANA_SAMPLES"])/"helicopter-blade.katana"
        self.record = json.loads(source.read_text(encoding="utf-8-sig"))
        base,_,receipt,_,_ = convert(self.record,6.)
        plan = json.loads(Path("examples/helicopter-schedule.json").read_text())
        space = json.loads(Path("examples/helicopter-designs.json").read_text())
        plan["conditions"] = plan["conditions"][:1]
        choice = {**GEOMETRY,**space["variants"][-1]}
        shape = candidate(base,choice)
        point = dict(trial=1,condition=1,verification=True,status="eligible",upper_Wh=.42,
                     cells_per_radius=16,axial_m_s=0,density_kg_m3=1.225,duration_s=45,
                     required_N=5.8,rpm=2800,collective_deg=7.29)
        rows = [dict(design=1,status="withheld"),dict(design=2,status="withheld"),
                dict(design=3,status="selected",upper_Wh=.42,blade_mass_kg=.039,**choice)]
        winner = dict(case=shape.data(),plan=deepcopy(plan),status="selected",search_trials=[1],
                      selected=[point],verification=[dict(point)])
        self.report = dict(schema="vortex.design/1",geometry_hash=receipt["geometry_hash"],
                           plan=plan,baseline=base.data(),design_space=space,rows=rows,
                           studies=[None,None,winner],best=3)

    def test_new_project_and_pose(self):
        original = deepcopy(self.record)
        data,point,error = rebuild(self.record,self.report,1)
        case,_,_,project,_ = convert(data)
        self.assertEqual(original,self.record)
        self.assertNotEqual(data["project_id"],original["project_id"])
        self.assertFalse(data["results"])
        self.assertAlmostEqual(project.stations[-1].chord_mm,5.76)
        self.assertAlmostEqual(project.stations[-1].twist_deg,-.5)
        self.assertAlmostEqual(case.collective_deg,point["collective_deg"])
        self.assertEqual(case.rpm,2800)
        self.assertLess(error,1e-10)

    def test_wrong_source_and_condition(self):
        with self.assertRaisesRegex(ValueError,"one-based"):
            rebuild(self.record,self.report,0)
        self.report["geometry_hash"] = "stale"
        with self.assertRaisesRegex(ValueError,"pose"):
            rebuild(self.record,self.report,1)

    def test_inconsistent_selection(self):
        for key,value in (("best",1),("best",0),("best",True)):
            with self.assertRaisesRegex(ValueError,"consistent"):
                rebuild(self.record,{**self.report,key:value},1)
        study = self.report["studies"][-1]
        study["selected"][0]["rpm"] = 3500
        with self.assertRaisesRegex(ValueError,"scheduled path"):
            rebuild(self.record,self.report,1)
        study["verification"][0]["rpm"] = 3500
        with self.assertRaisesRegex(ValueError,"Command"):
            rebuild(self.record,self.report,1)

    def test_changed_geometry(self):
        self.report["rows"][-1]["tip_twist_deg"] = -2
        with self.assertRaisesRegex(ValueError,"design space"):
            rebuild(self.record,self.report,1)
