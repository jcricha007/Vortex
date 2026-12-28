import math
from dataclasses import replace
from pathlib import Path
import unittest

import numpy as np

from vortex.case import Case
from vortex.flight import analyze
from vortex.forward import compare
from vortex.motion import gradient,peak_tip_speed


class MotionTests(unittest.TestCase):
    def setUp(self):
        self.c = Case.read("examples/robin.json")

    def test_linear_inflow(self):
        self.assertEqual(gradient(0,0),0)
        self.assertAlmostEqual(gradient(5,0),15*math.pi/32)
        self.assertEqual(analyze(self.c)["summary"],analyze(self.c,model={"inflow":"linear"})["summary"])
        a = analyze(self.c,20,model={"inflow":"linear"})
        tip = [r["tip_induced_m_s"] for r in a["azimuth"]]
        self.assertGreater(tip[0],tip[36])
        self.assertAlmostEqual(np.mean(tip),a["summary"]["induced_m_s"])
        self.assertLess(abs(a["summary"]["momentum_residual_N"]),1e-7)

    def test_flap_rate_and_clocking(self):
        model = dict(flap_deg=[1.,2.,3.])
        a = analyze(self.c,5,model=model)["azimuth"]
        b = analyze(replace(self.c,rotation=-1),5,model=model)["azimuth"]
        self.assertAlmostEqual(a[0]["flap_deg"],3.)
        self.assertAlmostEqual(a[18]["flap_deg"],4.)
        self.assertAlmostEqual(a[0]["flap_rate_rad_s"],self.c.omega*math.radians(3))
        self.assertAlmostEqual(a[0]["flap_rate_rad_s"],-b[0]["flap_rate_rad_s"])

    def test_advancing_tip_limit_between_samples(self):
        c = replace(self.c,phase_deg=7.5)
        r = analyze(c,35,samples=24)["summary"]
        exact = math.hypot(c.tip_speed+35,r["induced_m_s"])/c.speed_of_sound_m_s
        self.assertAlmostEqual(r["advancing_tip_mach"],exact)
        with self.assertRaisesRegex(ValueError,"Mach"):
            analyze(replace(c,speed_of_sound_m_s=331.),35,samples=24)

    def test_continuous_tip_peak(self):
        t = np.arange(65536)*(2*math.pi/65536)
        x,y = np.cos(t),np.sin(t)
        for sign in (-1,1):
            c = replace(self.c,rotation=sign,axial_m_s=2.)
            for v,induced,kx,flap in [(0,3,0,[1,0,0]),(25,5,1.2,[0,0,0]),
                                      (0,3,0,[0,0,5]),(11,9,.75,[3,-6,4])]:
                angles = np.deg2rad(flap)
                cone,b,d = angles
                rate = sign*c.omega*(d*x-b*y)
                normal = c.axial_m_s+induced*(1+kx*x)+c.radius_m*rate+v*x*(cone+b*x+d*y)
                dense = np.hypot(c.tip_speed+sign*v*y,normal).max()
                peak = peak_tip_speed(c,v,induced,kx,angles)
                self.assertGreaterEqual(peak+1e-10,dense)
                self.assertAlmostEqual(peak,dense,places=6)

    def test_central_hinge(self):
        model = dict(inflow="linear",inertia_kg_m2=.04)
        uniform = analyze(self.c,model=model)
        a = uniform["summary"]
        self.assertAlmostEqual(a["thrust_N"],analyze(self.c)["summary"]["thrust_N"])
        arm_m = self.c.root*self.c.radius_m
        first = uniform["azimuth"][0]
        moment = first["root_flap_Nm"]+arm_m*first["thrust_N"]
        self.assertAlmostEqual(moment,.04*self.c.omega**2*math.radians(a["flap_deg"][0]),places=7)
        b = analyze(self.c,20,cos_deg=1.,model=model)["summary"]
        self.assertLess(math.hypot(b["Mx_Nm"],b["My_Nm"]),1e-6)
        self.assertGreater(b["balance_iterations"],0)
        self.assertLess(b["balance_residual_Nm"],1e-7)
        replay = analyze(self.c,20,cos_deg=1.,model=dict(inflow="linear",flap_deg=b["flap_deg"]))
        self.assertAlmostEqual(b["thrust_N"],replay["summary"]["thrust_N"],places=6)

    def test_flight_replay(self):
        lines = Path("examples/robin.csv").read_text().splitlines()
        r = compare(self.c,"\n".join((lines[0],lines[8])),"measured",
                    model={"inflow":"linear","inertia_kg_m2":.04})
        self.assertEqual(r["rows"][0]["status"],"compared")
        self.assertAlmostEqual(r["rows"][0]["bias_pct"],72.51,places=2)

    def test_reject_invalid_motion(self):
        for invalid in [dict(inertia_kg_m2=0),dict(inflow="custom"),dict(flap_deg=[12,1,0]),
                        dict(flap_deg=[0,0,0],inertia_kg_m2=.04),dict(inertia_kg_m2=.0001)]:
            with self.assertRaises(ValueError):
                analyze(self.c,model=invalid)
        with self.assertRaisesRegex(ValueError,"hub trim"):
            analyze(self.c,trim=True,model={"inertia_kg_m2":.04})
