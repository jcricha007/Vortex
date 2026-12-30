import importlib.util
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from vortex.nonlinear import deck, evaluate, fields, inputs, launch


class Reader(unittest.TestCase):
    def test_wrong_transfer_and_incomplete_job(self):
        with tempfile.TemporaryDirectory() as root:
            d = Path(root)
            (d/"rotor.json").write_text('{"schema":"vortex.rotor-transfer/2"}')
            with self.assertRaisesRegex(ValueError,"twice"):
                inputs(d,1)
            (d/"job.log").write_text("Job finished")
            (d/"job.sta").write_text("title\nheader\n1 1 1 1 1 1 1")
            with self.assertRaisesRegex(ValueError,"step"):
                fields(d,2)
            (d/"job.sta").write_text("title\nheader\n1 1 1 1 1 1 1\n2 1 1 1 2 1 1")
            (d/"job.dat").write_text("displacements (vx,vy,vz) for set NALL and time 1\n\n1 0 0 0\n1 0 0 0")
            with self.assertRaisesRegex(ValueError,"node"):
                fields(d,2)


@unittest.skipUnless(importlib.util.find_spec("anvil"),"optional ANVIL")
class Solid(unittest.TestCase):
    def setUp(self):
        from anvil.solids import applied_forces
        from test_solid import block
        self.case = block(8)
        self.fixed = sorted(self.case.mesh.region_nodes("ymin"))
        self.f = applied_forces(self.case)
        self.data = deck(self.case,self.fixed,self.f,500,1600)

    def test_single_spin_and_dead_load(self):
        self.assertEqual(self.data.count("CENTRIF"),1)
        self.assertEqual(self.data.count("NLGEOM"),2)
        self.assertEqual(self.data.count("1.e-5,1.e-5,,,1.e-5"),2)
        self.assertNotIn("*CONTROLS",deck(self.case,self.fixed,self.f,500,1600,controls="solver"))
        with self.assertRaises(ValueError):
            deck(self.case,self.fixed,self.f,500,1600,controls="loose")
        self.assertLess(self.data.index("*END STEP"),self.data.index("*CLOAD"))
        with self.assertRaises(ValueError):
            deck(self.case,self.fixed,self.f,500,np.nan)

    @unittest.skipUnless(os.getenv("VORTEX_CCX"),"set VORTEX_CCX to run native CalculiX")
    def test_rotating_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)/"run"
            launch(d,self.data,os.environ["VORTEX_CCX"],1)
            report = evaluate(d,self.case,self.fixed,self.f,500,1600)
            a,b = report["steps"]
            expected = 1600*.02**2*.4*.2*(500*np.pi/30)**2
            self.assertAlmostEqual(-a["reaction"][1],expected,delta=.01)
            self.assertAlmostEqual(b["reaction"][2],10,delta=.001)
            # The radial force also contributes moment on the deflected blade.
            self.assertLess(b["reaction"][3],4.)
            self.assertGreater(b["reaction"][3],3.95)
            self.assertLess(b["max_moment_error_Nm"],1.e-4)
            self.assertGreater(b["peak_m"],a["peak_m"])
            with self.assertRaisesRegex(ValueError,"Unbalanced"):
                evaluate(d,self.case,self.fixed,2*self.f,500,1600)
            # Self-equilibrated corruption has no net force or moment.
            free = [i for i in range(len(self.f)) if i not in self.fixed]
            bad = self.f.copy()
            arm = np.diff(np.asarray(self.case.mesh.nodes)[free[:2]],axis=0)[0]
            bad[free[:2]] += np.array([arm,-arm])
            with self.assertRaisesRegex(ValueError,"Unbalanced"):
                evaluate(d,self.case,self.fixed,bad,500,1600)
