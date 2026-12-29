import json
from pathlib import Path
import unittest

import numpy as np

from tests.test_laminate import rectangular
from vortex.grip import moments, response, support
from vortex.rotating import discretize, project


class GripTests(unittest.TestCase):
    def setUp(self):
        self.h = dict(seat_mm=24.,shoulder_mm=55.,root_mm=100.,pin_mm=110.,pin_end_mm=5.,
                      width_mm=20.,plate_mm=4.,gap_mm=8.,journal_mm=6.,clearance_mm=.05,
                      pin_diameter_mm=4.,collective_deg=0.,stop_deg=20.)
        self.spec = json.loads(Path("examples/rotating-grip.json").read_bytes())
        self.material = json.loads(Path("examples/rotating-isotropic.json").read_bytes())

    def test_plate_section_and_projection(self):
        I = moments(70.,self.h,None)
        self.assertAlmostEqual(I[0],.02*(.016**3-.008**3)/12,places=16)
        self.assertAlmostEqual(I[1],.008*.02**3/12,places=16)
        self.assertTrue((moments(110.,self.h,None)<I).all())
        r,k = support(self.h,None,self.spec)
        self.assertAlmostEqual(r[2],.11)
        self.assertAlmostEqual(k[0,1,1],200.e9*np.pi*.006**4/4/.031)

    def test_capture_mass_shear_and_restrained_dofs(self):
        grip = self.h,self.spec,None
        b,_ = discretize(rectangular(),self.material,24,grip)
        self.assertAlmostEqual(b.mass.sum(),1.28)
        f = project(b,np.array([.105,1.1]),np.array([[0.,0.,1.],[10.,0.,2.]]))
        self.assertTrue((f[:3]==0.).all())
        state = b.solve(f,0.)
        info = response(b,state,grip)
        self.assertTrue((state["q"][~b.free]==0.).all())
        self.assertGreater(info["journal_and_grip_energy_J"],0.)
        np.testing.assert_allclose(info["pin_force_N"],[10.,0.,3.])
        self.assertAlmostEqual(info["average_pin_double_shear_Pa"]*np.pi*.004**2/2,info["pin_shear_N"])
        self.assertAlmostEqual(info["average_jaw_bearing_Pa"]*2*.004**2,info["pin_shear_N"])

    def test_hardware_errors(self):
        for k,v in (("width_mm",1.),("journal_mm",0.),("shoulder_mm",104.)):
            with self.assertRaises(ValueError):
                support(dict(self.h,**{k:v}),None,self.spec)
        with self.assertRaisesRegex(ValueError,"roots differ"):
            discretize(rectangular(),self.material,12,(dict(self.h,root_mm=99.),self.spec,None))
        with self.assertRaises(ValueError):
            support(self.h,None,dict(self.spec,pitch_Nm_rad=-8.))
