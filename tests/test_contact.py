import importlib.util
import unittest

import numpy as np

from vortex.contact import solve


@unittest.skipUnless(importlib.util.find_spec("scipy"),"optional SciPy")
class GripTests(unittest.TestCase):
    h = dict(root_mm=40,pin_mm=45,pin_end_mm=5,gap_mm=6,width_mm=14,
             pin_diameter_mm=3,plate_mm=2,clearance_mm=.05)
    spec = dict(retained_preload_N=800,friction=.2,face_pa_m=2.e12,
                tangential_pa_m=7.e11,bearing_pa_m=1.2e13)

    def test_preload_and_stick(self):
        r,rows = solve(self.h,self.spec,[40,0,0,0,0,0])
        np.testing.assert_allclose(r["face_loads_N"],[800,800],atol=1.e-6)
        np.testing.assert_allclose(r["friction_force_N"],[40,0],atol=1.e-6)
        self.assertAlmostEqual(r["pin_diameter_m"],.0029)
        self.assertEqual(r["pin_resultant_N"],0.)
        self.assertEqual(r["sliding_fraction"],0.)
        self.assertTrue(all(a["pressure_pa"]>=0 for a in rows))

    def test_bearing_and_gap(self):
        slip = {**self.spec,"friction":0.}
        def run(c):
            return solve({**self.h,"clearance_mm":c},slip,[500,0,0,0,0,0])[0]
        a,b = run(0.),run(.05)
        for d in (a,b):
            self.assertAlmostEqual(d["pin_resultant_N"],500,places=4)
            self.assertLess(d["moment_error_Nm"],1.e-6)
        self.assertGreater(b["translation_m"][0]-a["translation_m"][0],.00005)

    def test_separation_and_overload(self):
        r,_ = solve(self.h,self.spec,[0,0,100,0,4.8,0])
        self.assertGreater(r["open_fraction"],0)
        np.testing.assert_allclose(r["face_loads_N"],[750,850],atol=1.e-5)
        with self.assertRaises(ValueError):
            solve(self.h,self.spec,[0,0,1700,0,0,0])
        with self.assertRaises(ValueError):
            solve(self.h,{**self.spec,"friction":0},[0,0,0,0,0,1.])
