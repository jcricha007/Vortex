import json
from pathlib import Path
import unittest

import numpy as np

from vortex.laminate import laminate, zones
from vortex.rotating import discretize


def rectangular():
    corners = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*[.02,.01]
    return dict(span=np.array([.1,1.1]),profiles=np.stack((corners,corners)),
                chord=np.array([[-.04,0.]]*2),quarter=np.zeros((2,2)))


class LaminateTests(unittest.TestCase):
    def setUp(self):
        self.card = json.loads(Path("examples/rotating-laminate.json").read_bytes())
        self.plies = self.card["zones"][0]["bands"][0]["plies"]
        self.library = self.card["materials"]

    def test_principal_directions_and_balance(self):
        e,g,rho = laminate(self.plies[:1],self.library)
        self.assertAlmostEqual(e/135.e9,1.)
        self.assertAlmostEqual(g/5.e9,1.)
        self.assertEqual(rho,1580)
        self.assertAlmostEqual(laminate(self.plies[3:4],self.library)[0]/9.e9,1.)
        self.assertGreater(laminate(self.plies[1:3],self.library)[1],g)
        with self.assertRaisesRegex(ValueError,"balanced"):
            laminate(self.plies[:2],self.library)

    def test_band_area_second_moment_and_drop_location(self):
        self.card["zones"][0]["bands"][0]["inner_scale"] = .5
        first = zones(self.card)[0]
        self.assertAlmostEqual(first["density_kg_m3"],.75*1580+.25*110)
        self.assertAlmostEqual(first["inertia_density_kg_m3"],.9375*1580+.0625*110)
        blade,_ = discretize(rectangular(),self.card,7)
        self.assertAlmostEqual(min(abs(blade.center[:,0]-.3)),0.)
        self.assertAlmostEqual(min(abs(blade.center[:,0]-.82)),0.)
        mass = sum(z["density_kg_m3"]*length*.04*.02 for z,length in zip(zones(self.card),[.2,.52,.28]))
        self.assertAlmostEqual(blade.mass.sum(),mass)

    def test_isotropic_recovery(self):
        iso = dict(E_pa=70.e9,G_pa=70.e9/2.6,density_kg_m3=1600.)
        self.card["core"] = iso
        self.library["UD"].update(E1_pa=70.e9,E2_pa=70.e9,G12_pa=iso["G_pa"],nu12=.3,density_kg_m3=1600.)
        for row in zones(self.card):
            for k,v in zones(iso)[0].items():
                if k!="end":
                    self.assertAlmostEqual(row[k]/v,1.)

    def test_incomplete_and_reversed_schedule(self):
        self.card["zones"][-1]["end"] = .97
        with self.assertRaisesRegex(ValueError,"end at 1"):
            zones(self.card)
        self.card["zones"][1]["end"] = .1
        with self.assertRaisesRegex(ValueError,"increase"):
            zones(self.card)
