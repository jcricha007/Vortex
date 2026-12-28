import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

from vortex.solid_layers import classify, sample


class BandTests(unittest.TestCase):
    def test_eccentric_ring_and_boundary(self):
        p = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])+[3,6]
        idx,inside = classify(np.tile(p,(4,1,1)),np.array([[3.,6.],[3.5,6],[3.9,6],[1.,6]]),[.8,.4])
        np.testing.assert_array_equal(idx,[2,1,0,0])
        np.testing.assert_array_equal(inside,[True,True,True,False])
        reverse = classify(np.tile(p[::-1],(4,1,1)),np.array([[3.,6.],[3.5,6],[3.9,6],[1.,6]]),[.8,.4])
        np.testing.assert_array_equal(reverse[0],idx)

    @unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("scipy"),"needs ANVIL")
    def test_uniform_limit_and_unresolved_skin(self):
        from tests.test_solid import block
        from vortex.solid import responses
        case = block(6)
        rings = np.array([[[r,x,z] for x,z in [(-.01,-.01),(.01,-.01),(.01,.01),(-.01,.01)]]
                          for r in [0.,.4]])
        e,nu = case.material.young_modulus_pa,case.material.poisson_ratio
        g = e/(2*(1+nu))
        spec = dict(core_E_pa=e,core_nu=nu,materials=[dict(E_xz_pa=e,G_pa=[g]*3,nu=[nu]*3)],
                    shells=[dict(E1_pa=e,E2_pa=e,G12_pa=g,nu12=nu,angle_deg=0,
                                 density_kg_m3=1600,inner_scale=.65)])
        bands = sample(case.mesh,rings,spec,1600)
        a = responses(case,1600,[0.,2000])
        b = responses(case,1600,[0.,2000],bands=bands)
        self.assertAlmostEqual(a["mass_kg"],b["mass_kg"])
        for x,y in zip(a["rows"],b["rows"]):
            self.assertAlmostEqual(x["solid_axial_m"]/y["solid_axial_m"],1.,places=6)
        spec["shells"][0]["inner_scale"] = .999999
        with self.assertRaisesRegex(ValueError,"Unresolved"):
            sample(case.mesh,rings,spec,1600)

    def test_example_requires_anisotropic_constants_per_band(self):
        from vortex.layup import section
        spec = json.loads(Path("examples/solid-bands.json").read_bytes())
        self.assertEqual(len(spec["shells"]),len(spec["materials"]))
        self.assertGreater(section(spec["core_E_pa"],550,spec["shells"])["EI_pa"],spec["core_E_pa"])
