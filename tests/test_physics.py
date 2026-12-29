"""Discrete operator checks, blade force identities and integrated regression cases."""
import math
import unittest
from unittest.mock import patch
from dataclasses import replace
from pathlib import Path

import numpy as np

from vortex.case import Case
from vortex.disk import Disk
from vortex.grid import Grid
from vortex.solver import Run, totals


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
HOVER = replace(Case.read(EXAMPLES / "hover.json"), cells_per_radius=8)
AXIAL = replace(Case.read(EXAMPLES / "propeller.json"), cells_per_radius=8)


class GridTests(unittest.TestCase):
    def test_large_grid_transform_matches_dense_projection(self):
        c = replace(AXIAL,cells_per_radius=32)
        grid = Grid(c)
        with patch.dict("sys.modules",{"scipy.fft":None}):
            dense = Grid(c)
        self.assertIsNone(dense.dct)
        nr,nz = grid.shape
        rng = np.random.default_rng(17)
        u = rng.standard_normal((nr,nz+1))
        v = rng.standard_normal((nr+1,nz))
        u[:,0],v[0] = c.axial_m_s,0.
        a,b = u.copy(),v.copy()
        pressure = dense.project(a,b,.002)
        np.testing.assert_allclose(grid.project(u,v,.002),pressure,atol=1e-9,rtol=1e-10)
        np.testing.assert_allclose(u,a,atol=1e-10)
        np.testing.assert_allclose(v,b,atol=1e-10)
        self.assertLess(np.abs(grid.divergence(u,v)).max(),2e-8)

    def test_projection_random_field(self):
        grid = Grid(AXIAL)
        nr, nz = grid.shape
        rng = np.random.default_rng(22)
        u = rng.standard_normal((nr, nz + 1))
        v = rng.standard_normal((nr + 1, nz))
        u[:, 0], v[0] = AXIAL.axial_m_s, 0
        grid.project(u, v, 0.005)
        self.assertLess(np.abs(grid.divergence(u, v)).max(), 2e-9)
        np.testing.assert_array_equal(u[:, 0], AXIAL.axial_m_s)
        np.testing.assert_array_equal(v[0], 0)
        # An already projected field should be unchanged.
        before = u.copy()
        grid.project(u, v, 0.005)
        np.testing.assert_allclose(u, before, atol=1e-11)

    def test_force_free_uniform_flow(self):
        run = Run(replace(AXIAL, polar=((-90, 0, 0), (90, 0, 0)), max_steps=10))
        s = run.solve()["summary"]
        self.assertEqual(s["thrust_N"], 0)
        self.assertEqual(s["shaft_power_W"], 0)
        self.assertIsNone(s["propulsive_efficiency"])
        np.testing.assert_array_equal(run.u, AXIAL.axial_m_s)
        np.testing.assert_array_equal(run.angular, 0)
        np.testing.assert_array_equal(run.p, 0)

    def test_angular_flux_balance_and_axis_symmetry(self):
        run = Run(HOVER)
        g = run.grid
        run.angular[:] = g.r**2 * 30
        _, dv, dl = g.transport(run.u, run.v, run.angular)
        # The fixed non-swirling inlet has a half-cell diffusive flux.
        np.testing.assert_allclose(dl[:, 0], -2 * g.nu * run.angular[:, 0] / g.h**2)
        np.testing.assert_allclose(dl[:, 1:], 0, atol=2e-12)
        np.testing.assert_allclose(dv[:, 0], 30**2 * g.rf[1:-1, 0])
        run.angular[:] = np.random.default_rng(0).uniform(size=g.shape)
        run.angular[:, :2] = 0
        _, _, dl = g.transport(run.u, run.v, run.angular)
        self.assertAlmostEqual(float((dl * g.volume[:, None]).sum()), 0, places=10)

    def test_thrust_and_torque_injected_once(self):
        run = Run(HOVER)
        g, loads = run.grid, run.sample()
        # Inspect the predictor before any pressure forces act on the fluid.
        g.project = lambda u, v, dt: np.zeros(g.shape)
        run.advance(loads)
        mass = HOVER.density_kg_m3 * g.volume[:, None]
        self.assertAlmostEqual(float((mass * run.u).sum() / run.time), loads["dT_N"].sum())
        self.assertAlmostEqual(float((mass * run.angular).sum() / run.time), loads["dQ_Nm"].sum())


class BladeTests(unittest.TestCase):
    def test_analytic_no_inflow(self):
        case = replace(HOVER, polar=((-10, -1, 0.02), (10, 1, 0.02)))
        disk = Disk(case)
        zeros = np.zeros_like(disk.r)
        loads = disk.loads(zeros, zeros)
        force = case.blade_count * 0.5 * case.density_kg_m3 * (case.omega * disk.r)**2
        force *= disk.chord * disk.dr
        np.testing.assert_allclose(loads["dT_N"], force * 0.8)
        np.testing.assert_allclose(loads["dQ_Nm"], force * disk.r * 0.02)
        self.assertAlmostEqual(disk.dr.sum(), case.radius_m * 5 / 6)
        self.assertFalse(loads["polar_limited"].any())

    def test_polar_limits_and_tip(self):
        disk = Disk(replace(HOVER, polar=((-1, -0.1, 0.02), (1, 0.1, 0.02))))
        zero = np.zeros_like(disk.r)
        self.assertTrue(disk.loads(zero, zero)["polar_limited"].all())
        factors = disk.loads(zero + 8, zero)["tip_factor"]
        self.assertTrue(np.all((factors > 0) & (factors <= 1)))
        self.assertLess(factors[-1], factors[0])

    def test_ideal_hover_identity(self):
        t = 130.0
        vi = math.sqrt(t / (2 * math.pi * HOVER.radius_m**2 * HOVER.density_kg_m3))
        s = totals(HOVER, {"dT_N": np.array([t]), "dQ_Nm": np.array([t * vi / HOVER.omega])})
        self.assertAlmostEqual(s["figure_of_merit"], 1.0)
        self.assertAlmostEqual(s["CP"], s["CQ"])
        self.assertIsNone(s["propulsive_efficiency"])


class SolutionTests(unittest.TestCase):
    def test_hover_regression_and_boundary_mass(self):
        run = Run(HOVER)
        data = run.solve()
        s, rings, g = data["summary"], data["rings"], run.grid
        self.assertTrue(s["converged"])
        # Regression of this discretization, independent of the experimental comparison.
        self.assertAlmostEqual(s["CT"], 0.004869, delta=0.00003)
        self.assertAlmostEqual(sum(rings["dT_N"]), s["thrust_N"])
        self.assertAlmostEqual(sum(rings["dQ_Nm"]) * HOVER.omega, s["shaft_power_W"])
        self.assertLess(s["max_divergence_s_inv"], 1e-9)
        axial_flux = np.dot(g.volume / g.h, run.u[:, -1] - run.u[:, 0])
        side_flux = 2 * np.pi * g.rf[-1, 0] * g.h * run.v[-1].sum()
        self.assertAlmostEqual(axial_flux + side_flux, 0, places=9)
        self.assertGreater(axial_flux, 0)
        self.assertGreater(np.max(data["field"]["swirl_m_s"]), 0)
        self.assertLess(s["load_change"], 0.001)
        self.assertLess(s["field_change"], 0.003)

    def test_axial_power_and_efficiency(self):
        data = Run(AXIAL).solve()
        s = data["summary"]
        self.assertTrue(s["converged"])
        self.assertGreater(s["thrust_N"], 0)
        self.assertLess(s["propulsive_efficiency"], 1.0)
        self.assertAlmostEqual(s["propulsive_efficiency"],
                               AXIAL.axial_m_s * s["thrust_N"] / s["shaft_power_W"])
        self.assertIsNone(s["figure_of_merit"])

    def test_density_scaling(self):
        low = replace(AXIAL, max_steps=45)
        high = replace(low, density_kg_m3=2 * low.density_kg_m3)
        a, b = (Run(c).solve()["summary"] for c in (low, high))
        self.assertAlmostEqual(b["thrust_N"], 2 * a["thrust_N"])
        self.assertAlmostEqual(b["CT"], a["CT"])
        self.assertFalse(a["converged"])

    def test_short_run_cannot_claim_convergence(self):
        data = Run(replace(HOVER, max_steps=1)).solve()
        self.assertFalse(data["summary"]["converged"])
        self.assertEqual([r["step"] for r in data["history"]], [0, 1])
        self.assertTrue(any("Step limit" in s for s in data["warnings"]))
