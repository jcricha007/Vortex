from dataclasses import replace
from itertools import product
from unittest import TestCase
import numpy as np

from tests.test_physics import HOVER
from vortex.disk import Disk
from vortex.experimental import measured
from vortex.polars import PolarGrid, StripLookup
from vortex.sectionstudy import compile_grid


class InterpolationTests(TestCase):
    def test_measured_law_and_exported_holdout_are_consistent(self):
        a = "reynolds,alpha_deg,cl,cd\n1000,0,.1,.1\n1000,4,.5,.1\n"
        b = "2000,0,.2,.07\n2000,4,.6,.07\n"
        c = "4000,0,.3,.05\n4000,4,.7,.05\n"
        p = measured(a+b+c, "repeat", "inverse-sqrt")
        self.assertEqual(len(p["reynolds"]), 17)
        self.assertEqual(p["measured_reynolds"], [1000,2000,4000])
        self.assertAlmostEqual(p["log_holdouts"][0]["cd_mae"], .005)
        g = PolarGrid(measured(a+c, "held out", "inverse-sqrt")["grid"])
        d = g.evaluate(0., 2000, 0., 2.)[1]
        self.assertAlmostEqual(d, .1/np.sqrt(2))
        self.assertAlmostEqual(p["holdouts"][0]["cd_mae"], abs(d-.07))
        self.assertTrue(g.evaluate(0., 999, 0., 2.)[2])
        self.assertAlmostEqual(PolarGrid(p["grid"]).evaluate(0.,2000,0.,2.)[1], .07)
        with self.assertRaises(ValueError):
            measured(a+c, "other", "linear")

    def test_six_sweeps_fit_native_reynolds_limit(self):
        from vortex.airfoil import katana_csv
        def source(n):
            return "reynolds,alpha_deg,cl,cd\n" + "".join(
                f"{i*1000},{a},.2,.04\n" for i,a in product(range(1,n+1),[-2,2]))
        p = measured(source(6),"test","inverse-sqrt")
        self.assertEqual(len(p["reynolds"]),31)
        self.assertTrue(set(p["measured_reynolds"])<=set(p["reynolds"]))
        self.assertEqual(len(katana_csv(p).splitlines()),1+4*31*2)
        with self.assertRaisesRegex(ValueError,"32 Reynolds"):
            katana_csv(measured(source(17),"test","inverse-sqrt"))

    def test_station_grid_checks_fingerprints_and_measurements(self):
        stations = [dict(radius=r, index=i, sha256=str(i)*64) for i,r in enumerate([.2,1.])]
        req = dict(sections=stations, geometry_hash="f"*64, observed_Re=[1100,3500],
                   observed_alpha_deg=[0.,1.])
        data = "station,profile_sha256,reynolds,alpha_deg,cl,cd\n"+"".join(
            f"{i},{str(i)*64},{re},{a},.2,{1/np.sqrt(re)}\n"
            for i,re,a in product((0,1),(1000,2000,4000),(-1,2)))
        result = compile_grid(req, data, "measured", "test", "inverse-sqrt")
        self.assertEqual(len(result["grid"]["rows"]), 68)
        self.assertEqual(len(result["station_log_holdouts"]), 2)
        with self.assertRaises(ValueError):
            compile_grid(req, data, "computed", "test", "inverse-sqrt")
        with self.assertRaises(ValueError):
            compile_grid(req, data.replace("0"*64,"1"*64), "measured", "test", "inverse-sqrt")

    def test_fixed_span_matches_full_interpolator(self):
        rng = np.random.default_rng(331)
        span = np.linspace(.06,.99,18)
        angle = rng.uniform(-12,15,(5,18))
        re = rng.uniform(10,3e5,(5,18))
        for radial, levels, q in product(((0.,),(.1,.6,.9)), ((1000,),(1000,20000,2e5)), (False,True)):
            rows = [[r,l,0,a,*rng.random(2+q).tolist()]
                    for r,l,a in product(radial, levels, (-11.,0.,6.,10.))]
            grid = PolarGrid(dict(source="fixture",rows=rows))
            fast = StripLookup(grid,span)
            for test,reference in zip(fast.evaluate(re,angle),grid.evaluate(span,re,0.,angle),strict=True):
                np.testing.assert_allclose(test, reference, atol=1e-14, rtol=0)

    def test_mach_dependent_grid_takes_general_path(self):
        rows = [[0,1,ma,a,.5,.02] for ma,a in product((0,.2),(-20,20))]
        disk = Disk(replace(HOVER, polar_grid=dict(source="fixture", rows=rows)))
        self.assertIsNone(disk.lookup)
        np.testing.assert_allclose(disk.loads(disk.r,0.)["Cl"],.5)
