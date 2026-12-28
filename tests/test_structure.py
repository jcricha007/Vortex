import importlib.util
import unittest

import numpy as np

from vortex import structure
from vortex.convergence import cross_check
from vortex.solid import responses
from tests.test_solid import block
from tests.test_beam import cantilever


def isotropic(e,nu):
    return dict(E_pa=[e]*3,G_pa=[e/(2*(1+nu))]*3,nu=[nu]*3)


class StructureTests(unittest.TestCase):
    def test_beam_rotational_springs(self):
        rigid = cantilever(divisions=8)
        flex = cantilever(divisions=8,grip_stiffness=[10000.,20000.])
        self.assertAlmostEqual(flex["reaction_flap_Nm"],-100.)
        self.assertAlmostEqual(flex["stations"][0]["axial_slope"],-.01)
        self.assertAlmostEqual(flex["stations"][-1]["axial_m"]-rigid["stations"][-1]["axial_m"],-.01)
        self.assertAlmostEqual(flex["bending_potential_J"]-rigid["bending_potential_J"],.5)

    def test_invalid_models(self):
        for spec in ({},isotropic(10,.7),isotropic(10,-1.1),isotropic(-10,.3),
                     dict(isotropic(10,.3),G_pa=[1.,0.,1.])):
            with self.assertRaises(ValueError):
                structure.material(spec)
        for bad in ([0,1],[10],[True,10],[1,float("nan")]):
            with self.assertRaises(ValueError):
                structure.grip(bad)
        with self.assertRaisesRegex(ValueError,"isotropic"):
            cross_check({"report":{"grip_Nm_rad":[1,2]}},1.)

    def test_span_compliance(self):
        spec = dict(E_pa=[10e9,70e9,10e9],G_pa=[5e9,4e9,5e9],nu=[.04,.30,.28])
        strain = np.linalg.solve(structure.material(spec),[0,70e6,0,0,0,0])
        np.testing.assert_allclose(strain,[-.00028,.001,-.00028,0,0,0],atol=1e-15)


@unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("scipy"),
                     "requires ANVIL and SciPy")
class SolidGripTests(unittest.TestCase):
    def test_equivalent_isotropic(self):
        from anvil.solids import elasticity
        c = block(4)
        spec = isotropic(c.material.young_modulus_pa,c.material.poisson_ratio)
        np.testing.assert_allclose(structure.material(spec),elasticity(c.material),atol=1e-5)
        a,b = [responses(c,1600,[0,1200],orthotropic=material)["rows"] for material in (None,spec)]
        for x,y in zip(a,b):
            self.assertAlmostEqual(x["solid_axial_m"],y["solid_axial_m"],places=10)

    def test_solid_spring_response(self):
        c = block(6)
        rigid = responses(c,1600,[0])["rows"][0]
        flexible = responses(c,1600,[0],grip=[500,1000])["rows"][0]
        # Fz = -10 N at 0.4 m. The grip rotates -4/500 radians.
        self.assertAlmostEqual(flexible["grip_x_rad"],-.008)
        self.assertAlmostEqual(flexible["grip_z_rad"],0.)
        self.assertAlmostEqual(flexible["solid_axial_m"]-rigid["solid_axial_m"],.0032)
        self.assertAlmostEqual(flexible["grip_energy_J"],.016)
        self.assertAlmostEqual(flexible["aero_work_J"]-rigid["aero_work_J"],.016)
