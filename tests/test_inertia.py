import unittest
from types import SimpleNamespace

import numpy as np

from vortex.inertia import body_loads
from vortex.transfer import balance

try:
    from anvil.solids import EDGES
except ImportError:
    EDGES = None


@unittest.skipUnless(EDGES, "Requires ANVIL's C3D10 shape functions")
class SolidInertiaTests(unittest.TestCase):
    def setUp(self):
        vertices = np.vstack((np.zeros(3), np.eye(3)))
        nodes = np.vstack((vertices, [(vertices[i]+vertices[j])/2 for i, j in EDGES]))
        self.mesh = SimpleNamespace(nodes=nodes, tetrahedra=[tuple(range(10))])

    def test_analytic_mass_center_and_spin(self):
        loads, info = body_loads(self.mesh, 6., 2., [0, 0, 0], angular_accel=3.)
        self.assertAlmostEqual(info["mass_kg"], 1.)
        self.assertAlmostEqual(info["polar_inertia_kg_m2"], .2)
        np.testing.assert_allclose(info["centroid_m"], [.25]*3)
        np.testing.assert_allclose(loads.sum(axis=0), [1.75, .25, 0.])
        self.assertAlmostEqual(np.cross(self.mesh.nodes, loads).sum(axis=0)[2], -.6)
        reverse, _ = body_loads(self.mesh, 6., -2., [0, 0, 0], angular_accel=3.)
        self.assertAlmostEqual(np.cross(self.mesh.nodes, reverse).sum(axis=0)[2], .6)
        fast, _ = body_loads(self.mesh, 6., 4., [0, 0, 0])
        np.testing.assert_allclose(fast, 2*(loads+reverse), atol=1e-14)

    def test_frame_acceleration_and_curvature(self):
        self.mesh.nodes += [1, 2, 3]
        applied, info = body_loads(self.mesh, 6., 2., [1, 2, 3], gravity=[0, 0, -9.8],
                                   acceleration=[2, 0, 1])
        np.testing.assert_allclose(applied.sum(axis=0), [-1., 1., -10.8])
        self.mesh.nodes[4, 1] -= .04
        _, curved = body_loads(self.mesh, 6., 2., [1, 2, 3], angular_accel=-2.)
        self.assertGreater(curved["mass_kg"], info["mass_kg"])
        self.assertLess(curved["balance"]["max_moment_error_Nm"], 1e-12)

    def test_normalize_curved_volume_to_one_blade_mass(self):
        self.mesh.nodes[4,1] -= .04
        motion = dict(angular_accel=3.,gravity=[0,0,-9.8],acceleration=[1,0,0])
        forces,info = body_loads(self.mesh,None,-4.,np.zeros(3),blade_mass_kg=2.,**motion)
        self.assertEqual(info["mass_kg"],2.)
        self.assertGreater(info["volume_m3"],1/6)
        self.assertAlmostEqual(info["density_kg_m3"]*info["volume_m3"],2.)
        other,reference = body_loads(self.mesh,2./info["volume_m3"],-4.,[0,0,0],**motion)
        np.testing.assert_allclose(forces,other,atol=1.e-13)
        self.assertAlmostEqual(info["polar_inertia_kg_m2"],reference["polar_inertia_kg_m2"])

    def test_conflicting_mass_and_bad_motion(self):
        for rho,mass in ((6.,2.),(None,0.),(None,float("inf"))):
            with self.assertRaises(ValueError):
                body_loads(self.mesh,rho,2.,[0,0,0],blade_mass_kg=mass)
        with self.assertRaisesRegex(ValueError,"direction"):
            body_loads(self.mesh,6.,0.,[0,0,0],angular_accel=1.)
        with self.assertRaisesRegex(ValueError,"origin"):
            body_loads(self.mesh,6.,1.,[0,0,float("nan")])

    def test_invalid_inputs_and_resultant(self):
        for rho in (0., -1., float("nan")):
            with self.assertRaises(ValueError):
                body_loads(self.mesh, rho, 3., [0, 0, 0])
        with self.assertRaisesRegex(ValueError, "three components"):
            body_loads(self.mesh, 2., 3., [0, 0, 0], gravity=[1, 2])
        self.mesh.nodes[:, 1] *= -1
        with self.assertRaisesRegex(ValueError, "Jacobian"):
            body_loads(self.mesh, 2., 3., [0, 0, 0])
        x = self.mesh.nodes
        with self.assertRaisesRegex(ValueError, "close"):
            balance(x, x, x, x, expected=np.zeros(6))
