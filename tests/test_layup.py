import json
from pathlib import Path
import unittest

import numpy as np

from vortex import layup
from vortex.beam import solve
from vortex.case import Case
from vortex.design import assessor

SHELL = dict(inner_scale=.5,E1_pa=70e9,E2_pa=10e9,G12_pa=4e9,nu12=.3,
             angle_deg=0,density_kg_m3=1500.)
CONTACT = dict(length_m=.117,flap_N_m2=3e8,edge_N_m2=4e8)


def blade(**kwargs):
    profile = np.array([[-1,-2],[1,-2],[1,2],[-1,2]])*.01
    return solve([0,1],[profile]*2,0.,[[1,15,-100]],10e9,500,0.,**kwargs)


class LayupTests(unittest.TestCase):
    def test_concentric_stiffness_and_stress(self):
        c = blade(shells=[SHELL])
        self.assertAlmostEqual(c["modeled_mass_kg"],.02*.04*1250)
        ei = .02*.04**3/12*(70e9*(1-.5**4)+10e9*.5**4)
        self.assertAlmostEqual(c["stations"][-1]["axial_m"],-100/(3*ei))
        self.assertAlmostEqual(c["stations"][0]["max_normal_Pa"]/1e6,
                               70e9*(100*.02+15*.01*4)/ei/1e6,places=5)
        self.assertEqual(layup.section(10e9,500,[dict(SHELL,angle_deg=90)])["EI_pa"],10e9)
        a,b = [layup.section(10e9,500,[dict(SHELL,angle_deg=d)]) for d in (-45,45)]
        self.assertEqual(a,b)

    def test_equivalent_material(self):
        base = blade()
        same = blade(shells=[dict(SHELL,angle_deg=90,density_kg_m3=500)])
        self.assertAlmostEqual(same["modeled_mass_kg"],base["modeled_mass_kg"])
        self.assertAlmostEqual(same["stations"][-1]["axial_m"],base["stations"][-1]["axial_m"])

    def test_finite_contact_conserves_force_and_moment(self):
        a,b = [blade(contact=CONTACT,divisions=n) for n in (24,64)]
        for r in (a,b):
            self.assertAlmostEqual(r["reaction_axial_N"],100,places=4)
            self.assertAlmostEqual(r["reaction_tangent_N"],-15,places=4)
            self.assertAlmostEqual(r["reaction_flap_Nm"],-100,places=4)
            self.assertAlmostEqual(r["reaction_edge_Nm"],-15,places=4)
            self.assertGreater(r["support_energy_J"],0)
            self.assertNotEqual(r["stations"][0]["axial_m"],0)
        self.assertAlmostEqual(a["stations"][-1]["axial_m"],b["stations"][-1]["axial_m"],places=5)

    def test_inputs(self):
        for layers in ([],[SHELL,SHELL],[dict(SHELL,G12_pa=0)],[dict(SHELL,nu12=3)]):
            with self.assertRaises(ValueError):
                blade(shells=layers)
        with self.assertRaises(ValueError):
            blade(contact=CONTACT,grip_stiffness=[1,1])
        spec = json.loads(Path("examples/blade-layup.json").read_text())
        with self.assertRaisesRegex(ValueError,"inactive"):
            assessor(Case.read("examples/propeller.json"),None,
                     dict(young_pa=10e9,density_kg_m3=500,max_normal_pa=2e8,**spec))
