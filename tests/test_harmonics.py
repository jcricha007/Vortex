from dataclasses import replace
import math
from pathlib import Path
import unittest

import numpy as np

from vortex.case import Case
from vortex.flight import analyze
from vortex.inflow import Axial,rate
from vortex.motion import angles,peak_flap,peak_tip_speed,settings
from vortex.observations import fit


class HigherMotionTests(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/robin.json")

    def test_solved_moment_each_frequency(self):
        c = self.case
        model = dict(inflow="linear",inertia_kg_m2=.04,hinge_m=.0508,
                     first_moment_kg_m=.075,harmonics=4)
        out = analyze(c,20,model=model)
        psi = np.radians([r["azimuth_deg"] for r in out["azimuth"]])
        moments = [r["hinge_flap_Nm"] for r in out["azimuth"]]
        flap = out["summary"]["flap_deg"]
        self.assertEqual(len(flap),9)
        for k in range(1,5):
            a = 2*np.array([np.cos(k*psi),np.sin(k*psi)])@moments/len(psi)
            stiffness = c.omega**2*((1-k*k)*.04+.0508*.075)
            np.testing.assert_allclose(a,stiffness*np.deg2rad(flap[2*k-1:2*k+1]),atol=1e-7)
        replay = analyze(c,20,model=dict(inflow="linear",hinge_m=.0508,flap_deg=flap))
        self.assertAlmostEqual(replay["summary"]["thrust_N"],out["summary"]["thrust_N"],places=6)

    def test_peaks_and_rates(self):
        t = np.arange(100000)*2*math.pi/100000
        terms = np.radians([1,-3,2,.7,-1,.3,.2,-.7,-.8])
        value,derivative = angles(t,terms)
        self.assertAlmostEqual(peak_flap(terms),abs(value).max(),places=8)
        np.testing.assert_allclose(derivative[1:-1],np.gradient(value,t)[1:-1],atol=1e-8)
        for sign in (1,-1):
            c = replace(self.case,rotation=sign)
            normal = 7*(1+.8*np.cos(t)-.25*np.sin(t))+15*np.cos(t)*value
            normal += sign*c.omega*(c.radius_m-.05)*derivative
            ref = np.hypot(c.tip_speed+sign*15*np.sin(t),normal).max()
            self.assertAlmostEqual(ref,peak_tip_speed(c,15,7,.8,terms,-.25,.05),places=6)

    def test_flight_trace(self):
        obs = Path("examples/c8534-approx.csv").read_text()
        fitted = fit(obs,{"C8534":[]},settings(dict(harmonics=3)))["fits"]["C8534"]
        self.assertAlmostEqual(fitted["flap_deg"]["rms"],.11189765)
        for m in [dict(harmonics=5),dict(harmonics=True),dict(flap_deg=[1,2,3,4]),
                  dict(flap_deg=[10,0,0,0,2.1])]:
            with self.assertRaises(ValueError):
                settings(m)

    def test_axial_balance_and_step(self):
        c = self.case
        steady = Axial(c).equilibrium()
        vi = steady["induced_m_s"]
        self.assertAlmostEqual(analyze(c)["summary"]["induced_m_s"],vi)
        self.assertAlmostEqual(rate(c.radius_m,steady["thrust_N"],c.density_kg_m3,0.,vi),0.,places=7)
        step = Axial(replace(c,collective_deg=c.collective_deg+1))
        vf = step.equilibrium()["induced_m_s"]
        coarse = step.advance(vi,.005)["induced_m_s"]
        self.assertTrue(vi<coarse<vf)
        def integrate(n):
            v = vi
            for _ in range(n):
                v = step.advance(v,.005/n)["induced_m_s"]
            return v
        fine = integrate(8)
        self.assertLess(abs(integrate(2)-fine),abs(coarse-fine)/10)
        self.assertAlmostEqual(step.advance(vf,.001)["induced_m_s"],vf)
        with self.assertRaises(ValueError):
            step.advance(vi,0)
