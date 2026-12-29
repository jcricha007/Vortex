import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.case import Case
from vortex.hover_map import plan


class MapTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read("examples/hover.json"),collective_deg=6)
        self.req = dict(geometry_hash="a"*64,pose_hash="b"*64,sections=[dict(sha256="c"*64)])

    def run_plan(self,c,r):
        with patch("vortex.hover_map.envelope",side_effect=[(c,r),(self.case,self.req)]):
            return plan(["high","low"],[1200,1000],[3000,400000],24,4)

    def test_sorted_map_and_distinct_pose(self):
        rows = self.run_plan(replace(self.case,collective_deg=8),dict(self.req,pose_hash="d"*64))
        self.assertEqual([r[1].collective_deg for r in rows],[6,8])
        self.assertEqual(rows[0][3],[1000,1200])
        self.assertEqual(rows[1][1].tip_subdivisions,4)
        self.assertFalse(rows[1][1].wake_enabled)
        self.assertIn("Illustrative",rows[0][1].source_notes[-1])

    def test_reject_changed_source_airfoil_and_stale_pose(self):
        c=replace(self.case,collective_deg=8)
        r=dict(self.req,pose_hash="d"*64)
        for other,request in [(c,self.req),(self.case,r),(c,dict(r,geometry_hash="e"*64)),
                              (c,dict(r,sections=[dict(sha256="f"*64)])),(replace(c,rotation=-1),r),
                              (replace(c,axial_m_s=3.),r),(replace(c,density_kg_m3=1.),r)]:
            with self.assertRaises(ValueError):
                self.run_plan(other,request)

    def test_reject_speed_errors_before_solving(self):
        with patch("vortex.hover_map.envelope",return_value=(self.case,self.req)):
            for speeds in ([1000,1000],[1000,-800],[],[float("inf")],list(range(100,130))):
                with self.assertRaises(ValueError):
                    plan(["a"],speeds,[3000,400000],24,4)
