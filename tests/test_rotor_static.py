import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from tests.test_solid import block
from vortex.rotor_static import analyze, equilibrium, internal_forces, resultants


class StaticSourceTests(unittest.TestCase):
    def test_wrong_schema_or_missing_blades(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for schema in ("vortex.rotor-transfer/1","vortex.rotor-transfer/2"):
                (d/"rotor.json").write_text(json.dumps(dict(schema=schema,blades=[])))
                with self.assertRaises(ValueError):
                    analyze(d,d/"out")
                self.assertFalse((d/"out").exists())


@unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("scipy"),
                     "requires ANVIL and SciPy")
class ClampTests(unittest.TestCase):
    def axial(self):
        from anvil.solids import SolidForce, applied_forces
        case = block(4)
        # Uniform axial tension has a closed form when Poisson's ratio is zero.
        material = case.material.model_copy(update={"poisson_ratio":0.})
        load = case.surface_loads[0].model_copy(update={"total_force_n":(0.,100.,0.)})
        f = applied_forces(case.model_copy(update={"surface_loads":[load]}))
        forces = [SolidForce(node=int(i),force_n=tuple(f[i])) for i in np.flatnonzero(f.any(axis=1))]
        return case.model_copy(update={"material":material,"forces":forces,"surface_loads":[]})

    def test_axial_extension_and_energy(self):
        case = self.axial()
        info,u,fixed,support = equilibrium(case,"ymin",[0,100,0,0,0,0])
        xyz = np.asarray(case.mesh.nodes)
        target = 100*xyz[:,1]/(70.e9*.02**2)
        np.testing.assert_allclose(u[:,1],target,atol=1.e-13)
        np.testing.assert_allclose(u[:,[0,2]],0,atol=1.e-13)
        np.testing.assert_allclose(support.sum(axis=0),[0,-100,0],atol=1.e-10)
        self.assertAlmostEqual(info["strain_energy_J"],.5*100*max(target),places=13)
        self.assertLess(info["residual"],1.e-10)
        self.assertTrue(np.all(u[fixed]==0))

    def test_constrained_point_force_changes_reaction_only(self):
        from anvil.solids import SolidForce, applied_forces
        case = self.axial()
        node = case.supports[0].node
        direct = SolidForce(node=node,force_n=(4.,0.,3.))
        updated = case.model_copy(update={"forces":case.forces+[direct]})
        expected = resultants(np.asarray(case.mesh.nodes),applied_forces(updated))
        info,u,_,_ = equilibrium(updated,"ymin",expected)
        np.testing.assert_allclose(info["reactions"],-expected,atol=1.e-9)
        self.assertAlmostEqual(info["max_displacement_m"],100*.4/(70.e9*.02**2),places=13)
        with self.assertRaisesRegex(ValueError,"differ"):
            equilibrium(updated,"ymin",[0,100,0,0,0,0])
        with self.assertRaisesRegex(ValueError,"clamped"):
            equilibrium(updated,"ymax",expected)

    def test_rigid_translation_has_no_internal_force(self):
        case = self.axial()
        f,energy = internal_forces(case,np.tile([.12,-.13,.5],(len(case.mesh.nodes),1)))
        np.testing.assert_array_equal(f,0.)
        self.assertEqual(energy,0.)
