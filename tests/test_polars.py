from dataclasses import replace
from itertools import product
import unittest

import numpy as np

from tests.test_physics import HOVER
from vortex.polars import PolarGrid, read_grid
from vortex.reference import bemt
from vortex.solver import Run
from tools.neuralfoil_grid import generate


class GridDataTests(unittest.TestCase):
    def setUp(self):
        self.rows = [(x, re, m, a, x + np.log10(re) + m + a/100., .03, .72)
                     for x, re, m, a in product((0, 1), (1e4, 1e6), (0, .6), (-20, 20))]
        self.rows = [list(map(float, row)) for row in self.rows]

    def test_interpolation_and_limits(self):
        grid = PolarGrid({"source": "synthetic", "rows": self.rows})
        cl, cd, limited, trust = grid.evaluate(.5, 1e5, .3, np.array([0, 40]))
        np.testing.assert_allclose(cl, [5.8, 6])
        np.testing.assert_allclose(cd, .03)
        np.testing.assert_allclose(trust, .72)
        np.testing.assert_array_equal(limited, [False, True])
        for bad in (self.rows[:-1], self.rows + self.rows[:1]):
            with self.assertRaises(ValueError):
                PolarGrid({"source":"test", "rows": bad})
        with self.assertRaises(ValueError):
            PolarGrid({**grid.data, "sha256":"wrong"})

    def test_singleton_axes_csv_and_solve(self):
        csv = "radius_fraction,reynolds,mach,alpha_deg,cl,cd\n0,10000,0,-10,-1,.02\n0,10000,0,10,1,.02\n"
        grid = read_grid(csv, "test section")
        c = replace(HOVER, polar_grid=grid, max_steps=2)
        run = Run(c)
        np.testing.assert_allclose(run.sample()["Cl"], .8)
        self.assertIn("sha256", run.solve()["case"]["polar_grid"])
        with self.assertRaises(ValueError):
            replace(c, polar=((-1,-.1,.02),(1,.1,.02)))

    def test_neuralfoil_contract(self):
        class Provider:
            def get_aero_from_dat_file(self, **kw):
                return dict(CL=kw["alpha"]*.1, CD=[.02,.02], analysis_confidence=[.9,.8])
        rows = generate(Provider(), "example", [50000,100000], [-1,1], "large")
        self.assertEqual(len(rows),4)
        self.assertAlmostEqual(rows[2][4],-.1)

    def test_bemt_angular_momentum(self):
        result = bemt(HOVER)
        self.assertTrue(result["valid"])
        self.assertGreater(result["torque_Nm"], 0)
        run = Run(HOVER)
        self.assertAlmostEqual(np.dot(result["dT_dr_N_m"],run.disk.dr),result["thrust_N"])
        self.assertFalse(bemt(replace(HOVER,collective_deg=0,axial_m_s=15))["valid"])
        self.assertEqual(Run(replace(HOVER,domain_scale=1.5)).grid.shape,(36,108))
