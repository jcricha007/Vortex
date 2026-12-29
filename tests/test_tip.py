from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from vortex.anvil import read_run
from vortex.case import Case
from vortex.disk import Disk
from vortex.output import records
from vortex.solver import Run


class TipTests(unittest.TestCase):
    def setUp(self):
        self.case = replace(Case.read("examples/hover.json"),cells_per_radius=8,
                            sections=((.2,.05,0.),(.93,.05,0.),(.998,.025,0.),(1.,.012,0.)),
                            collective_deg=8,root_cutout=.2,tip_subdivisions=4,wake_enabled=False)

    def test_preserves_chord_area_and_outer_station_breaks(self):
        c = self.case
        disk = Disk(c)
        edges = (disk.r+.5*disk.dr)/c.radius_m
        for r in [.9,.93,.998,1.]:
            self.assertLess(np.min(abs(edges-r)),1e-13)
        expected = sum(.5*(a[1]+b[1])*(b[0]-a[0]) for a,b in zip(c.sections,c.sections[1:]))
        self.assertAlmostEqual(disk.chord @ disk.dr,c.radius_m*expected)
        self.assertAlmostEqual(disk.dr.sum(),.8*c.radius_m)
        self.assertEqual(Case.parse(c.data()),c)
        self.assertNotIn("tip_subdivisions",replace(c,tip_subdivisions=1).data())
        for bad in (True,3,16,2.):
            with self.assertRaisesRegex(ValueError,"subdivisions"):
                replace(c,tip_subdivisions=bad)

    def test_scatter_signed_sources_once_per_annulus(self):
        c = replace(self.case,secondary=dict(spacing_R=.31,rotation=-1))
        run = Run(c)
        sampled = run.sample_all()
        for (disk,_,_),loads in zip(run.stages,sampled):
            for key,values in zip(("dT_N","dQ_Nm"),disk.integrate(loads)):
                self.assertAlmostEqual(values.sum(),sum(loads[key]))
                for parent,value in zip(disk.parents,values):
                    self.assertAlmostEqual(value,sum(loads[key][disk.active==parent]))
        run.advance(sampled)
        self.assertLess(np.abs(run.grid.divergence(run.u,run.v)).max(),1e-8)

    def test_structural_strips_round_trip(self):
        run = Run(self.case).solve()
        self.assertTrue(run["summary"]["converged"])
        with TemporaryDirectory() as tmp:
            path=Path(tmp)
            for name,data in records(run).items():
                (path/name).write_bytes(data.encode())
            rotor,_,rows,_ = read_run(path,blade=1)
        self.assertEqual(rotor,self.case)
        self.assertEqual(len(rows),len(run["rings"]["r_over_R"]))
        self.assertAlmostEqual(-sum(r["Fz_N"] for r in rows)*rotor.blade_count,
                               run["summary"]["thrust_N"])
