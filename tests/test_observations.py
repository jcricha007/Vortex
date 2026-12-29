import math
import unittest

import numpy as np

from vortex.case import Case
from vortex.flight import analyze
from vortex.forward import compare, HEADER
from vortex.motion import peak_tip_speed

DATA = ",".join(HEADER)+"\np,2000,8,0,9,0,0,thrust_N,200,,"
TRACE = """point,azimuth_deg,r_over_R,flap_deg,induced_m_s
p,0,0.5,3,11
p,90,0.5,4,8
p,180,0.5,1,9
p,270,0.5,0,12"""


class ObservationTests(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/robin.json")

    def test_fit_and_replay(self):
        r = compare(self.case,DATA,"fit",control_error_deg=.1,observations=TRACE)
        record = r["observations"]["fits"]["p"]
        np.testing.assert_allclose(record["model"]["flap_deg"],[2,1,2])
        np.testing.assert_allclose(record["model"]["gradient_xy"],[.2,-.4])
        self.assertAlmostEqual(record["induced_m_s"]["rms"],0.)
        self.assertEqual(len(r["points"]["p"]["control_corners"]),8)
        s = r["points"]["p"]["summary"]
        self.assertAlmostEqual(s["lateral_gradient"],-.4)
        self.assertAlmostEqual(s["tip_induced_max_m_s"],s["induced_m_s"]*(1+math.hypot(.2,.4)))
        self.assertNotAlmostEqual(s["induced_m_s"],10.)

    def test_incomplete_or_circular(self):
        for obs in (TRACE.replace("270","360"),TRACE.replace("p,0","x,0"),
                    TRACE.replace("0.5","1.5"),TRACE.rsplit("\n",1)[0],
                    TRACE.replace("0.5","0.001"),TRACE.replace(",11",",nan")):
            with self.assertRaises(ValueError):
                compare(self.case,DATA,"bad",observations=obs)
        for channel in ["flap_deg","tip_induced_m_s"]:
            measured = DATA.replace("thrust_N,200,,",channel+",1,,45")
            with self.assertRaises(ValueError):
                compare(self.case,measured,"circular",observations=TRACE)
            self.assertIn(channel,compare(self.case,measured,"holdout")["statistics"])

    def test_offset_harmonic_equilibrium(self):
        c = self.case
        model = dict(hinge_m=.0508,first_moment_kg_m=.075,inertia_kg_m2=.04)
        r = analyze(c,15,model=model)
        psi = np.radians([p["azimuth_deg"] for p in r["azimuth"]])
        moment = [p["hinge_flap_Nm"] for p in r["azimuth"]]
        measured = np.array([np.ones_like(psi),2*np.cos(psi),2*np.sin(psi)])@moment/len(psi)
        flap = np.deg2rad(r["summary"]["flap_deg"])
        stiffness = .0508*.075
        np.testing.assert_allclose(measured,c.omega**2*flap*[.04+stiffness,stiffness,stiffness],atol=1e-7)
        for bad in [dict(hinge_m=.4),dict(hinge_m=.05,inertia_kg_m2=.02),
                    dict(model,first_moment_kg_m=.0002),dict(first_moment_kg_m=.2)]:
            with self.assertRaises(ValueError):
                analyze(c,model=bad)

    def test_offset_peak(self):
        t = np.arange(65536)*(2*math.pi/65536)
        c = self.case
        a,b,d = np.deg2rad([1,4,-2])
        u,v = np.cos(t),np.sin(t)
        normal = 5*(1+.8*u-.3*v)+(c.radius_m-.05)*c.omega*(d*u-b*v)+15*u*(a+b*u+d*v)
        dense = np.hypot(c.tip_speed+15*v,normal).max()
        self.assertAlmostEqual(peak_tip_speed(c,15,5,.8,[a,b,d],-.3,.05),dense,places=6)
