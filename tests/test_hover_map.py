import math
import unittest
from dataclasses import replace
from unittest.mock import patch

from vortex.case import Case
from vortex.hover_map import disk_limits,plan
from vortex.map_review import reconcile
from vortex.tip_request import targets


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

    def test_reverse_flow_location_and_incidence(self):
        limits=disk_limits(dict(axial_m_s=[.03,-.01,3.5],r_over_R=[.05,.06,.11],
                                polar_limited=[True,False,False],alpha_deg=[-6.54,7.,8.]))
        self.assertEqual(limits,dict(min_axial_m_s=-.01,min_axial_r_R=.06,reversed_strips=1,
                                    limited_strips=1,min_alpha_deg=-6.54,max_alpha_deg=8.))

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

    def test_request_brackets_only_flagged_sections(self):
        a,b,c = sections = [dict(radius=r) for r in (.4,.94584,1.)]
        q = dict(r_R=.98,Re=39324.,alpha_deg=9.499)
        selected,levels,angles = targets(sections,[q,dict(q,r_R=1.,Re=60391.,alpha_deg=11.414)])
        self.assertEqual(selected,[b,c])
        self.assertEqual(levels,list(range(35000,65001,5000)))
        self.assertEqual((angles[0],angles[-1]),(8.5,12.))
        self.assertEqual(targets(sections,[dict(q,r_R=.4)])[0],[a])
        for flags in ([],[dict(q,r_R=.39)],[dict(q,alpha_deg=-1e6),q]):
            with self.assertRaises(ValueError):
                targets(sections,flags)

    def test_review_combines_pitch_slices_and_withholds_failed_points(self):
        def frame(cells,angles):
            rows = [dict(collective_deg=a,rpm=500,pose=str(a),hash="same",rotation=1,
                         model="medium",ncrit=9.,steps=9000,tip_mach=.1,min_Re=4000.,max_Re=50000.,
                         torque_Nm=100*30/(500*math.pi),
                         thrust_N=10. if cells==24 else 10.1,power_W=100.,
                         thrust_per_kW=100. if cells==24 else 101.,queries=5,covered=5,
                         review_strips=0,status="eligible",reason="") for a in angles]
            return dict(schema="vortex.hover-map/1",geometry="v",speeds=[500],collectives=angles,rows=rows,
                        limits=[2500,90000],blade_count=2,density_kg_m3=1.225,flow_inputs={"axial_m_s":0},
                        rotation=1,section_model="test",cells_per_radius=cells,tip_subdivisions=4,scope="test")
        a,b,c = frame(24,[6,9]),frame(38,[6]),frame(38,[9])
        for key,bad in (("torque_Nm",-1.),("steps",20001),("tip_mach",math.nan),("ncrit",5.),("model","small")):
            alt=frame(38,[6,9])
            alt["rows"][0][key]=bad
            with self.assertRaises(ValueError):
                reconcile([a,alt])
        left,right=frame(24,[6]),frame(38,[6])
        for m in (left,right):
            m["rotation"]=m["rows"][0]["rotation"]=-1
            m["rows"][0]["torque_Nm"]*=-1
        self.assertEqual(reconcile([left,right])["rows"][0]["status"],"eligible")
        with self.assertRaises(ValueError):
            reconcile([a,dict(b,alpha_limits=[-8,16]),c])
        b["rows"][0]["reversed_strips"]=1
        with self.assertRaisesRegex(ValueError,"eligibility"):
            reconcile([a,b,c])
        b["rows"][0]["reversed_strips"]=0
        c["rows"][0].update(status="review",reason="low confidence")
        r,s = reconcile([a,b,c])["rows"]
        self.assertAlmostEqual(r["thrust_spread_pct"],1.)
        self.assertIsNone(s["power_spread_pct"])
        self.assertIsNone(s["thrust_per_kW"])
        self.assertIn("low confidence",s["reason"])
        self.assertEqual(a["rows"][1]["status"],"eligible")
        for bad in ([a],[a,b],[a,b,c,c],[a,b,dict(c,rotation=-1)],[a,b,dict(c,flow_inputs={})]):
            with self.assertRaises(ValueError):
                reconcile(bad)
        c["rows"][0]["pose"]="wrong"
        with self.assertRaisesRegex(ValueError,"pose"):
            reconcile([a,b,c])

        old = dict(frame(38,[6,9]),max_steps=15000)
        new = dict(frame(38,[6]),max_steps=20000)
        for m in (old,new):
            m["rows"][0].update(model="medium",ncrit=9,steps=15000,case_sha256="a"*64)
        new["rows"][0].update(steps=17000,case_sha256="b"*64)
        for status in ("review","eligible"):
            old["rows"][0]["status"]=status
            with self.assertRaisesRegex(ValueError,"unsettled"):
                reconcile([a,old],[new])
        old["rows"][0].update(status="unsettled",reason="step limit")
        report=reconcile([a,old],[new])
        self.assertEqual(report["rows"][0]["status"],"eligible")
        self.assertEqual(report["retries"][0]["previous_steps"],15000)
        self.assertEqual(old["rows"][0]["status"],"unsettled")
        with self.assertRaises(ValueError):
            reconcile([a,old],[new,new])
        new["rows"][0]["steps"]=14000
        with self.assertRaises(ValueError):
            reconcile([a,old],[new])
