import unittest
import os

import numpy as np
from vortex.experimental import measured
from vortex.polars import PolarGrid
from vortex.airfoil import katana_csv


DATA = """reynolds,alpha_deg,cl,cd
1000,-3,-.3,.09
1000,0,0,.06
1000,4,.4,.10
2000,-2,-.1,.07
2000,1,.2,.06
2000,4,.5,.09
4000,-4,-.2,.08
4000,0,.2,.04
4000,3,.5,.07
"""


def block(re):
    return f"""Average Reynolds #:
{re}
Number of angles of attack:
2
 alpha / Cl / Cd / Spanwise Cd's >>>
-1 0 .03 .04 .02
1 .2 .04 .05 .03
Tabulated from data in test file
"""


class ExperimentalTests(unittest.TestCase):
    def test_union_and_held_out(self):
        r = measured(DATA, "tunnel")
        self.assertEqual(r["common_alpha_deg"],[-2,3])
        self.assertEqual(len(r["grid"]["rows"]),12)
        check = r["holdouts"][0]
        self.assertEqual(check["samples"], 2)
        self.assertAlmostEqual(check["cl_mae"],0.)
        self.assertAlmostEqual(check["cd_mae"],0.)
        g = PolarGrid(r["grid"])
        cl,cd,limited,_ = g.evaluate(.5,2000,0,1.)
        np.testing.assert_allclose([cl,cd],[.2,.06])
        self.assertFalse(limited)
        self.assertTrue(g.evaluate(.5,900,0,1)[2])
        self.assertTrue(g.evaluate(.5,1300,0,-2.01)[2])
        changed = measured(DATA.replace(".2,.06",".4,.06"),"tunnel")
        self.assertAlmostEqual(changed["holdouts"][0]["cl_mae"],.1)
        self.assertNotEqual(r["grid"]["sha256"],changed["grid"]["sha256"])

    def test_lsat_mean_and_validation(self):
        raw = "Airfoil: Test\nBuilder: example\nComment: clean\nNumber of Reynolds #'s:\n2\n"+block(50000)+block(150000)
        result = measured(raw,"test")
        self.assertEqual(result["grid"]["rows"][0][-1],.03)
        self.assertEqual(result["holdouts"],[])
        for bad in [raw.replace("150000","50000"),raw.replace("Cd /","Cm /"),raw+block(40000),
                    raw.replace("attack:\n2","attack:\n3"),DATA.replace("4000,3","4000,0"),
                    DATA.replace(".4,.10",".4,-.10"),DATA.replace(".5,.09","nan,.09"),
                    DATA.replace("2000,-2","2000,7").replace("2000,1","2000,6")]:
            with self.assertRaises(ValueError):
                measured(bad,"bad")

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_SAMPLES"), "native KATANA polar interpolator")
    def test_native_interpolation(self):
        from katana_app.polars import PolarTable
        result=measured(DATA,"test")
        rows=tuple(tuple(map(float,s.split(","))) for s in katana_csv(result).splitlines()[1:])
        ref=PolarTable(rows,"1"*64,"2"*64,"synthetic").interpolator
        grid=PolarGrid(result["grid"])
        for angle in (-1.5,0.,2.5):
            x=.4,1520.,.21,angle
            np.testing.assert_allclose(ref.evaluate(*x)[:2],grid.evaluate(*x)[:2],rtol=0,atol=1e-12)
