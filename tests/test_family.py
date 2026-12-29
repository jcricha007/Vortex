from pathlib import Path
import json
import unittest
from unittest.mock import patch

from vortex.case import Case
from vortex.design import rank, section_choices, study


class FamilyTests(unittest.TestCase):
    def setUp(self):
        self.case=Case.read("examples/propeller.json")
        self.plan=json.loads(Path("examples/family-schedule.json").read_bytes())
        self.spec=json.loads(Path("examples/rotor-family.json").read_bytes())

    def test_set_mass_decides_ties(self):
        a=dict(status="selected",upper_Wh=2,blade_mass_kg=.005,blade_count=4,design=1)
        b=dict(a,design=2,blade_mass_kg=.006,blade_count=3)
        self.assertEqual(rank([a,b])["design"],2)
        self.assertFalse(a["pareto"])

    def test_models_are_isolated(self):
        out=section_choices(self.case,self.spec["airfoils"])
        self.assertIsNone(out["baseline"].zero_lift_deg)
        self.assertTrue(out["MildCamber"].zero_lift_deg)
        for data in ({"name":{"source":"missing"}},{"baseline":{}},{"A":{"polar":[],"source":"none"}}):
            with self.assertRaises(ValueError):
                section_choices(self.case,data)

    def test_blade_count_reaches_schedule_and_mass_limit(self):
        calls=[]
        def schedule(c,plan,progress,check,elastic):
            data,bad=check(c,None)
            calls.append((c.blade_count,data["rotor_mass_kg"],bad))
            return dict(status="withheld",reason="test",upper_Wh=None,energy_Wh=None,selected=[])
        with patch("vortex.design.schedule",schedule),patch("vortex.design.assessor",return_value=lambda *_: (dict(blade_mass_kg=.005),[])):
            study(self.case,self.plan,self.spec)
        self.assertEqual([e[0] for e in calls],[3,2,4,3])
        self.assertEqual(calls[2][2],["max_rotor_mass_kg"])
        self.assertEqual(calls[1][2],[])
        for v in [dict(airfoil="unknown"),dict(blade_count=True),dict(blade_count=0),dict(blade_count=3)]:
            with self.assertRaises(ValueError):
                study(self.case,self.plan,dict(self.spec,variants=[v]))
