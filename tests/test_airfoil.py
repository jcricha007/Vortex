import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from vortex.airfoil import build, generate, katana_csv, naca, outline, profiles
from vortex.polars import PolarGrid, read_grid


XY = "section\n1 0\n.8 .03\n.25 .07\n0 0\n.25 -.07\n.8 -.03\n1 0"


class AirfoilTests(unittest.TestCase):
    def test_camber_and_units(self):
        self.assertEqual(naca("0012"),0)
        self.assertAlmostEqual(naca("2412"),-2.07724,places=4)
        self.assertAlmostEqual(naca("2415"),naca("2412"))
        self.assertEqual(outline(XY),0)
        self.assertLess(outline(XY.replace(".25 .07",".25 .14")),0)
        result=generate("0012",cd0=.01,quadratic=.03)
        grid=PolarGrid(result["grid"])
        lift,drag,limited,_=grid.evaluate(.55,1e5,.2,5)
        self.assertAlmostEqual(lift,2*np.pi*np.deg2rad(5))
        self.assertAlmostEqual(drag,.01+.03*lift**2)
        self.assertFalse(limited)
        self.assertTrue(grid.evaluate(.55,1e5,.2,15)[2])

    def test_grid_roundtrip(self):
        result=generate(text=XY)
        self.assertEqual(read_grid(result["csv"],"test")["sha256"],result["grid"]["sha256"])
        a=PolarGrid(result["grid"])
        b=PolarGrid(read_grid(katana_csv(result),"test"))
        for q in ((.3,55000,.27,4.7),(.62,600000,.46,-3)):
            np.testing.assert_allclose(a.evaluate(*q),b.evaluate(*q),atol=1e-12)
        self.assertEqual(len(b.axes[1]),2)

    def test_profile_handoff(self):
        data=("x_mm,y_mm,z_mm\n"+"\n".join(s.replace(" ",",")+",0" for s in XY.splitlines()[1:])).encode()
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)
            (path/"profiles-xy").mkdir()
            doc=dict(type="katana.cad-handoff",schema_version=1, units="mm",sections=[],files={})
            for i in (0,1):
                name=f"profiles-xy/{i:03d}.csv"
                (path/name).write_bytes(data)
                doc["files"][name]=dict(sha256=hashlib.sha256(data).hexdigest())
                doc["sections"].append(dict(radius_fraction=i,profile_file=name))
            (path/"manifest.json").write_text(json.dumps(doc))
            r=build(profiles(path),"test")
            self.assertEqual(len(r["grid"]["rows"]),82)
            (path/name).write_bytes(data+b" ")
            with self.assertRaisesRegex(ValueError,"digest"):
                profiles(path)

    def test_invalid(self):
        for code in ("hello","1012","0412","0000"):
            with self.assertRaises(ValueError):
                generate(code)
        for bad in ("",XY.replace(".25 .07",".25 nan"),XY.replace(".8 .03",".2 .03"),
                    XY.replace(".25 .07",".25 -.11")):
            with self.assertRaises(ValueError):
                outline(bad)
        with self.assertRaises(ValueError):
            generate("0012",cd0=-1)
