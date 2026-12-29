import unittest
from dataclasses import replace

import numpy as np

from tests.test_physics import HOVER
from vortex.output import records
from vortex.solver import Run


class CoaxialTests(unittest.TestCase):
    def test_disabled_reproduces_isolated_field(self):
        base = replace(HOVER, max_steps=18)
        off = replace(base, secondary={"enabled": False, "spacing_R": .35})
        self.assertEqual(Run(base).solve()["field"], Run(off).solve()["field"])

    def test_non_integer_spacing_conserves_source(self):
        case = replace(HOVER, secondary={"spacing_R": .31, "rotation": -1, "rpm": 1000})
        run = Run(case)
        loads = run.sample_all()
        run.grid.project = lambda u, v, dt: np.zeros(run.grid.shape)
        run.advance(loads)
        mass = run.mass[:, None]
        self.assertAlmostEqual((run.angular*mass).sum()/run.time, sum(a["dQ_Nm"].sum() for a in loads))
        self.assertAlmostEqual((run.u*mass).sum()/run.time, sum(a["dT_N"].sum() for a in loads))
        self.assertLess(loads[1]["dQ_Nm"].sum(), 0)

    def test_system_balances(self):
        data = Run(replace(HOVER, secondary={"spacing_R":.3, "rpm":1200})).solve()
        self.assertTrue(data["summary"]["converged"])
        upper, lower = [s["summary"] for s in data["stages"]]
        for k in ("thrust_N", "torque_Nm", "shaft_power_W"):
            self.assertAlmostEqual(data["summary"][k], upper[k]+lower[k])
        self.assertGreater(lower["shaft_power_W"], 0)
        self.assertLess(lower["torque_Nm"], 0)
        self.assertIn("rings-2.csv",records(data))

    def test_invalid_and_mirror(self):
        for bad in ({"spacing_R":.1}, {"rotation":0,"spacing_R":.3}, {"spacing_R":1,"axis":"x"}):
            with self.assertRaises(ValueError):
                replace(HOVER, secondary=bad)
        a = Run(replace(HOVER, max_steps=40)).solve()
        b = Run(replace(HOVER, max_steps=40, rotation=-1)).solve()
        self.assertEqual(a["field"]["axial_m_s"],b["field"]["axial_m_s"])
        self.assertAlmostEqual(a["summary"]["torque_Nm"],-b["summary"]["torque_Nm"])
        self.assertAlmostEqual(a["summary"]["shaft_power_W"],b["summary"]["shaft_power_W"])
