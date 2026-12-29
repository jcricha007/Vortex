import os
from dataclasses import replace
import unittest

import numpy as np

from vortex.case import MAX_CELLS, MAX_DOMAIN_SCALE
from vortex.grid import Grid, MAX_SHAPE
from vortex.native_flux import Transport
from vortex.solver import Run
from tests.test_physics import HOVER, AXIAL


class NativeTests(unittest.TestCase):
    def test_explicit_absolute_path_only(self):
        with self.assertRaisesRegex(ValueError,"absolute"):
            Transport("transport.dll")

    @unittest.skipUnless(os.getenv("VORTEX_TRANSPORT_LIBRARY"),"optional local transport library")
    def test_flux_parity(self):
        rng = np.random.default_rng(3328)
        for case in (HOVER,AXIAL,replace(HOVER,cells_per_radius=40),
                     replace(HOVER,cells_per_radius=MAX_CELLS,domain_scale=MAX_DOMAIN_SCALE),
                     replace(AXIAL,cells_per_radius=16,domain_scale=1.5,eddy_viscosity_ratio=0.)):
            g=Grid(case)
            nr,nz=g.shape
            u,v,L=(rng.normal(size=s) for s in ((nr,nz+1),(nr+1,nz),(nr,nz)))
            u[:,0],v[0]=case.axial_m_s,0.
            saved=[x.copy() for x in (u,v,L)]
            self.assertIsNotNone(g.native)
            native=g.transport(u,v,L)
            with self.assertRaisesRegex(ValueError,"dimensions"):
                g.transport(u[:,1:],v,L)
            g.native=None
            for a,b in zip(native,g.transport(u,v,L)):
                np.testing.assert_allclose(a,b,rtol=5e-13,atol=1e-9)
            for a,b in zip(saved,(u,v,L)):
                np.testing.assert_array_equal(a,b)

    @unittest.skipUnless(os.getenv("VORTEX_TRANSPORT_LIBRARY"),"optional local transport library")
    def test_largest_domain_step(self):
        c=replace(HOVER,cells_per_radius=MAX_CELLS,domain_scale=MAX_DOMAIN_SCALE,max_steps=2,wake_enabled=False)
        a,b=Run(c),Run(c)
        self.assertEqual(a.grid.shape,MAX_SHAPE)
        b.grid.native=None
        x,y=a.solve(),b.solve()
        for k in ("u","v","angular","p"):
            np.testing.assert_allclose(getattr(a,k),getattr(b,k),atol=1.e-8,rtol=1.e-9)
        self.assertAlmostEqual(x["summary"]["thrust_N"],y["summary"]["thrust_N"],places=9)

    @unittest.skipUnless(os.getenv("VORTEX_TRANSPORT_LIBRARY"),"optional local transport library")
    def test_integrated_pair(self):
        c=replace(HOVER,secondary=dict(spacing_R=.27,rotation=-1),max_steps=100)
        a,b=Run(c),Run(c)
        b.grid.native=None
        x,y=a.solve(),b.solve()
        for k in ("thrust_N","torque_Nm","shaft_power_W"):
            self.assertAlmostEqual(x["summary"][k],y["summary"][k],places=8)
        for k in ("u","v","angular","p"):
            np.testing.assert_allclose(getattr(a,k),getattr(b,k),atol=1.e-8,rtol=1.e-9)
