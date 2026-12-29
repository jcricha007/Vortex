from dataclasses import replace
import unittest

import numpy as np

from vortex.case import Case
from vortex.interaction import REFERENCE, reference, study
from vortex.solver import Run
from vortex.stage_audit import matrix, compare, computed_section


class StageAuditTests(unittest.TestCase):
    def setUp(self):
        self.base = replace(Case.read(REFERENCE),cells_per_radius=19)

    def test_matrix_preserves_gap_and_separates_geometry(self):
        entries = list(matrix(self.base))
        self.assertEqual(len(entries),7)
        for name,c,shift in entries:
            self.assertEqual(c.secondary,self.base.secondary)
            self.assertEqual(c.root,c.secondary_case().root)
            self.assertEqual(reference(c) is None,name.startswith("root"))
            self.assertEqual(bool(shift),name.startswith("offset"))
            self.assertEqual(c.eddy_viscosity_ratio!=self.base.eddy_viscosity_ratio,
                             name.startswith("diffusion"))
        with self.assertRaisesRegex(ValueError,"unchanged"):
            list(matrix(replace(self.base,rpm=3000)))

    def test_shift_keeps_both_disk_locations_and_total_sources(self):
        for shift in (-.5,0.,.5):
            run = Run(self.base,shift_cells=shift)
            g = run.grid
            # The velocity sampled at each disk must reproduce a linear axial field.
            run.u[:] = (np.arange(g.shape[1]+1)-g.plane)*g.h + 3.
            for i,(disk,faces,z) in enumerate(run.stages):
                self.assertAlmostEqual(sum(w for _,w in faces),1.)
                self.assertAlmostEqual(sum((j-g.plane)*w for j,w in faces),z*19)
                np.testing.assert_allclose(run.sample(i)["axial_m_s"],3.+z*self.base.radius_m)
                self.assertAlmostEqual(g.z[0],(.5-g.plane)*g.h)
        for x in (.51,-.501,True,float("nan")):
            with self.assertRaisesRegex(ValueError,"offset"):
                Run(self.base,shift_cells=x)

    def test_suppress_delta_if_either_run_failed(self):
        data = [dict(row=dict(variant=name,status=status,upper_uniform_CT=a,
                              lower_uniform_CT=b,cells=n))
                for n,status in [(19,"eligible"),(38,"review")]
                for name,a,b in [("nominal",1.,2.),("offset+0.5",1.1,2.4)]]
        rows = compare(data)
        self.assertAlmostEqual(rows[1]["upper_delta_pct"],10.)
        self.assertAlmostEqual(rows[1]["lower_delta_pct"],20.)
        self.assertIsNone(rows[-1]["lower_delta_pct"])
        data[1]["row"]["status"]="unsettled"
        self.assertIsNone(compare(data)[1]["upper_delta_pct"])

    def test_both_networks_supply_confidence(self):
        class Provider:
            __version__ = "test"

            @staticmethod
            def get_aero_from_coordinates(xy,alpha,Re,model_size,n_crit):
                np.testing.assert_allclose(xy[0],xy[-1])
                assert np.max(xy[:,1])>.059 and np.min(xy[:,1])<-.059
                return dict(CL=alpha/10,CD=1e3/Re,
                            analysis_confidence=np.full_like(alpha,.95 if model_size=="medium" else .7))
        grid = computed_section(Provider)
        self.assertEqual(len(grid["rows"]),624)
        self.assertTrue(all(r[-1]==.7 for r in grid["rows"]))

    def test_extended_travel_must_pass_both_starts(self):
        c = replace(self.base,cells_per_radius=9,max_steps=5000)
        for invalid in (0,9.9,1001,True,float("nan")):
            with self.assertRaises(ValueError):
                study(c,min_travel_R=invalid)
        result = study(c,seed_cells=8,start_tolerance_pct=.3,min_travel_R=40.)
        for t in result["trials"]:
            for h in (t["history"],t["start_check"]["uniform_history"]):
                self.assertGreaterEqual(h[-3]["travel_R"],40.)
                self.assertLess(h[-1]["field_change"],.003)
                self.assertLess(h[-1]["load_change"],.001)
        capped = study(replace(c,max_steps=10),min_travel_R=40.)
        self.assertIsNone(capped["rows"][0]["thrust_ratio"])
