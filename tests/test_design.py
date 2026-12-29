import json
import os
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from vortex.case import Case
from vortex.design import _rings,_posed,assessor,rank,study
from vortex.optimize import candidate
from vortex.surface import analytic
from vortex.solver import Run

import numpy as np


class DesignTests(unittest.TestCase):
    def setUp(self):
        self.c = replace(Case.read("examples/propeller.json"),cells_per_radius=8)
        self.spec = json.loads(Path("examples/designs.json").read_text())
        self.plan = json.loads(Path("examples/schedule.json").read_text())

    def test_pose_direction_and_scale(self):
        for spin in [1,-1]:
            base = replace(self.c,rotation=spin,phase_deg=12)
            source = _rings(base,analytic(base)[0])
            other = replace(base,collective_deg=1.5)
            expected = _rings(other,analytic(other)[0])
            x,y = _posed(base,other,source)
            np.testing.assert_allclose(x,expected[0])
            np.testing.assert_allclose(y,expected[1],atol=1.e-14)
            shape = candidate(base,{"root_chord_scale":1.2,"tip_chord_scale":1.2})
            np.testing.assert_allclose(_posed(base,shape,source)[1],1.2*source[1],atol=1e-14)

    def test_mass_energy_trade(self):
        def row(i,e,m,status="selected"):
            return dict(design=i,upper_Wh=e,blade_mass_kg=m,status=status)
        rows = [row(1,2,4),row(2,3,2),row(3,4,4),row(4,1,1,"withheld")]
        self.assertEqual(rank(rows)["design"],1)
        self.assertEqual([r["pareto"] for r in rows],[True,True,False,False])
        self.assertIsNone(rank(rows[-1:]))

    def test_invalid_plan(self):
        for spec in (dict(self.spec,variants=[{}]),dict(self.spec,variants=[dict(rpm=25)]),
                     dict(self.spec,beam={"young_pa":100}),dict(self.spec,variants=[dict(tip_chord_scale=-1)])):
            with self.assertRaises(ValueError):
                study(self.c,self.plan,spec)

    def test_strip_equilibrium_and_limits(self):
        c = self.c
        result = Run(c).solve()
        spec = dict(self.spec["beam"],max_blade_mass_kg=1e-7,max_normal_pa=1.,max_deflection_m=1e-9)
        values,bad = assessor(c,None,spec)(c,result)
        self.assertIn("max_blade_mass_kg",bad)
        self.assertIn("max_deflection_m",bad)
        self.assertIn("max_normal_pa",bad)
        self.assertGreater(values["root_tension_N"],0)
        self.assertGreater(values["grip_moment_nm"],0)

    def test_no_feasible_geometry(self):
        p = dict(self.plan,conditions=self.plan["conditions"][:1],rpms=[4800])
        # No bracket on this valid rotor. Force a failed trim without a long CFD loop.
        with patch("vortex.schedule.trim",side_effect=ValueError("no bracket")):
            r = study(self.c,p,self.spec)
        self.assertIsNone(r["best"])
        self.assertTrue(all(row["status"]=="withheld" for row in r["rows"]))

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_EXPORT"),"requires native export")
    def test_katana_pose_required(self):
        c = Case.read(Path(os.environ["VORTEX_KATANA_EXPORT"])/"case.json")
        with self.assertRaisesRegex(ValueError,"KATANA"):
            study(c,self.plan,self.spec)
