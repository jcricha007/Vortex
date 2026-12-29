from dataclasses import replace
import json
from pathlib import Path
import unittest

import numpy as np

from vortex.case import Case
from vortex.disk import Disk
from vortex.elastic import compliance,ElasticRun,validate
from vortex.schedule import schedule
from vortex.solver import Run


class TorsionTests(unittest.TestCase):
    def setUp(self):
        self.c = replace(Case.read("examples/propeller.json"),cells_per_radius=8,wake_enabled=False)
        self.spec = json.loads(Path("examples/elastic-designs.json").read_text())["elastic"]

    def test_constant_and_tapered_flexibility(self):
        d = Disk(replace(self.c,sections=[[.18,.02,15],[1.,.02,15]]))
        a = compliance(d,self.spec)
        expected = (np.minimum.outer(d.r,d.r)-.18*self.c.radius_m)/.08
        np.testing.assert_allclose(a,expected)
        d = Disk(self.c)
        a = compliance(d,self.spec)
        self.assertTrue(np.all(np.linalg.eigvalsh(a)>0))
        x = np.linspace(self.c.root*self.c.radius_m,d.r[-1],50001)
        r,c,_ = np.asarray(self.c.sections).T
        gj = .08*(np.interp(x/self.c.radius_m,r,c)/.02)**4
        ref = .5*np.sum(np.diff(x)*(1/gj[:-1]+1/gj[1:]))
        self.assertAlmostEqual(a[-1,-1],ref,places=7)

    def test_force_line_at_axis(self):
        c = self.c
        rigid = Run(c).solve()
        elastic = ElasticRun(c,{**self.spec,"axis_xc":.25}).solve()
        self.assertEqual(rigid["summary"],elastic["summary"])
        self.assertEqual(elastic["elastic"]["peak_twist_deg"],0.)

    def test_both_directions_and_closure(self):
        values = []
        for sign in [1,-1]:
            model = ElasticRun(replace(self.c,rotation=sign),self.spec)
            result = model.solve()
            self.assertTrue(result["summary"]["converged"])
            self.assertLess(result["elastic"]["twist_residual_deg"],1e-4)
            self.assertGreater(result["elastic"]["tip_twist_deg"],0.)
            np.testing.assert_allclose(model.offset,model.flex@model.moment,atol=2e-6)
            np.testing.assert_allclose(result["rings"]["pitch_deg"],
                                       np.rad2deg(model.rigid)+result["elastic"]["twist_deg"])
            values.append(result["summary"]["thrust_N"])
        self.assertAlmostEqual(*values)

    def test_limit_removes_candidate(self):
        plan = json.loads(Path("examples/schedule.json").read_text())
        plan.update(conditions=plan["conditions"][:1],rpms=[4800])
        del plan["verify_cells_per_radius"]
        result = schedule(self.c,plan,elastic=dict(self.spec,max_twist_deg=1.e-5))
        self.assertEqual(result["status"],"withheld")
        self.assertIn("elastic twist",result["rows"][0]["reason"])
        for edit in (dict(reference_GJ_Nm2=0),dict(axis_xc=2),dict(max_twist_deg=15)):
            with self.assertRaises(ValueError):
                validate({**self.spec,**edit})
