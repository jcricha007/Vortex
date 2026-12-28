import json
import os
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from vortex.beam import analyze, properties, solve
from vortex.case import Case
from vortex.output import records
from vortex.solver import Run


RECTANGLE = np.array([[-1,-2], [1,-2], [1,2], [-1,2]])*.01


def cantilever(omega=0, sections=RECTANGLE, **options):
    return solve([0,1], [sections]*2, 0, [[1,0,-100]], 70e9, 1600, omega, **options)


class BeamTests(unittest.TestCase):
    def test_rectangular_cantilever(self):
        b = cantilever(divisions=8)
        x = np.linspace(0,1,9)
        ei = 70e9*.02*.04**3/12
        np.testing.assert_allclose([p["axial_m"] for p in b["stations"]], -100*x*x*(3-x)/(6*ei))
        self.assertAlmostEqual(b["reaction_flap_Nm"], -100)
        self.assertAlmostEqual(b["reaction_axial_N"], 100)
        self.assertAlmostEqual(b["bending_potential_J"], 100**2/(6*ei))
        self.assertAlmostEqual(b["stations"][0]["max_normal_Pa"] / 1e6, 18.75)
        self.assertEqual(b["stations"][-1]["tangent_m"], 0)

    def test_spin_and_refinement(self):
        base, coarse, fine = cantilever(), cantilever(240, divisions=16), cantilever(-240, divisions=32)
        self.assertAlmostEqual(fine["modeled_mass_kg"], 1600*.02*.04)
        for p in fine["stations"]:
            self.assertAlmostEqual(p["tension_N"], 1600*.02*.04*240**2*(1-p["radius_m"]**2)/2)
        tip = fine["stations"][-1]["axial_m"]
        self.assertLess(base["stations"][-1]["axial_m"], tip)
        self.assertLess(tip, 0)
        self.assertAlmostEqual(coarse["stations"][-1]["axial_m"], tip, places=8)

    def test_principal_axes_and_centering(self):
        rotated = (RECTANGLE @ np.array([[1,1],[-1,1]]))/np.sqrt(2)
        _, _, i = properties(rotated)
        np.testing.assert_allclose(properties(rotated[::-1]+9)[-1], i)
        tip = cantilever(sections=rotated)["stations"][-1]
        np.testing.assert_allclose([tip["tangent_m"], tip["axial_m"]],
                                   np.linalg.solve(3*70e9*i, [0,-100]))
        self.assertNotEqual(tip["tangent_m"], 0)

    def test_bad_inputs_and_large_deflection(self):
        for invalid in (0, 1, 161, 3.5):
            with self.assertRaises(ValueError):
                cantilever(divisions=invalid)
        for bad in (RECTANGLE*0, RECTANGLE*np.nan, [[0,1],[1,1]]):
            with self.assertRaises(ValueError):
                cantilever(sections=bad)
        self.assertTrue(cantilever(sections=RECTANGLE*.5)["warnings"])
        with self.assertRaises(ValueError):
            solve([0,1], [RECTANGLE]*2, .4, [[.35,0,100]], 70e9, 1600, 0)

    def test_steady_strip_loads(self):
        case = replace(Case.read("examples/hover.json"), cells_per_radius=8, phase_deg=14)
        result = Run(case).solve()
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k, v in records(result).items():
                (root/k).write_text(v, encoding="utf-8")
            kw = dict(young_pa=70e9, density=1600)
            b = analyze(root, blade=2, **kw)
            json.dumps(b, allow_nan=False)
            self.assertIn("0012", b["section_model"])
            self.assertAlmostEqual(b["reaction_axial_N"], result["summary"]["thrust_N"]/case.blade_count,
                                   delta=1e-5)
            other = analyze(root, rectangle=[.02,.04], **kw)
            self.assertAlmostEqual(other["reaction_axial_N"], b["reaction_axial_N"], delta=1e-5)
            with self.assertRaisesRegex(ValueError,"clamp"):
                analyze(root, grip_m=case.radius_m, **kw)

    @unittest.skipUnless(os.getenv("VORTEX_ANVIL_RUN"), "enable the ANVIL integration checks")
    def test_anvil_reference(self):
        from anvil.beams import BeamCantilever, beam_reference
        ref = beam_reference(BeamCantilever(elements=8))
        b = cantilever(divisions=8)
        for key, axis in [("axial_m",1), ("axial_slope",5)]:
            np.testing.assert_allclose([p[key] for p in b["stations"]],
                                       np.array(ref["displacement_6dof"])[:,axis], atol=1e-12)
        self.assertAlmostEqual(ref["strain_energy_j"], b["bending_potential_J"])
        self.assertAlmostEqual(ref["spc_force_6dof"][0][1], b["reaction_axial_N"])

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_EXPORT") and os.getenv("VORTEX_ANVIL_RUN"),
                         "supply matching KATANA export and steady run")
    def test_katana_sections(self):
        b = analyze(Path(os.environ["VORTEX_ANVIL_RUN"]), katana=Path(os.environ["VORTEX_KATANA_EXPORT"]),
                    young_pa=70e9, density=1600)
        self.assertGreater(b["root_tension_N"], 0)
        self.assertTrue(b["katana"]["geometry_hash"])
        self.assertEqual(b["stations"][-1]["tension_N"], 0)
