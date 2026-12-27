import json
import unittest
from dataclasses import replace

import numpy as np

from vortex.case import Case
from vortex.output import records
from vortex.solver import Run
from vortex.wake import induced, path, simulate, trajectories


class WakeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = replace(Case.read("examples/coaxial.json"), cells_per_radius=8)
        cls.mean = Run(cls.case).solve()

    def test_smoothed_circular_ring(self):
        theta = np.linspace(0, 2*np.pi, 361)
        ring = np.c_[np.cos(theta), np.sin(theta), theta*0]
        velocity = sum(induced(np.zeros(3), a, b, 2., .04) for a,b in zip(ring,ring[1:]))
        np.testing.assert_allclose(velocity, [0,0,1/(1+.04**2)**1.5], atol=3e-5)

    def test_prescribed_helix(self):
        c = self.case
        field = dict(r_m=[0., 2.], z_m=[-1., 1.], radial_m_s=np.zeros((2,2)),
                     axial_m_s=np.full((2,2), 4.), swirl_m_s=np.zeros((2,2)))
        dt = 60/c.rpm/72
        xyz = path(field, c, 0, dt, 72)
        np.testing.assert_allclose(xyz[18], [0,-c.radius_m,18*dt*4], atol=1e-11)
        np.testing.assert_allclose(xyz[72], [c.radius_m,0,72*dt*4], atol=1e-11)

    def test_loads_and_archive(self):
        w = simulate(self.mean, 36, 3)
        s1,s2 = w["stages"]
        self.assertLess(s1["gamma_m2_s"]*s2["gamma_m2_s"], 0)
        self.assertGreater(s2["thrust_range_N"], 1)
        self.assertAlmostEqual(s1["encounter_Hz"][0], 2*s2["blade_passage_Hz"])
        for src, stage in zip(self.mean["stages"], w["stages"]):
            self.assertAlmostEqual(stage["history"][0]["thrust_N"], src["summary"]["thrust_N"])
            self.assertAlmostEqual(stage["history"][0]["torque_Nm"], src["summary"]["torque_Nm"])
        data = records(dict(self.mean, wake=w))
        self.assertIn("root-cycles.csv", data)
        self.assertEqual(len(json.loads(data["root-fatigue.json"])["channels"]), 16)
        for report, stage in zip(json.loads(data["blade-loads.json"])["stages"], w["stages"]):
            root = report["cuts"][0]
            for k in ("axial_N", "tangent_N", "flap_Nm", "edge_Nm"):
                self.assertAlmostEqual(root[k], stage["history"][0]["blade_1_root_"+k])
            for row in stage["history"]:
                self.assertAlmostEqual(sum(row[f"blade_{b}_root_axial_N"] for b in (1,2)), -row["thrust_N"])
                q = sum(row[f"blade_{b}_root_edge_Nm"] + root["r_m"]*row[f"blade_{b}_root_tangent_N"]
                        for b in (1,2))
                self.assertAlmostEqual(q, -row["torque_Nm"])
        spectrum = json.loads(data["wake-spectrum.json"])
        self.assertAlmostEqual(spectrum["channels"]["R2_thrust_N"]["peak_Hz"], s2["encounter_Hz"][0])
        self.assertAlmostEqual(spectrum["channels"]["R2_thrust_N"]["peak_to_peak"], s2["thrust_range_N"])
        self.assertIn("LINES 4 440", data["wake.vtk"])
        self.assertEqual(len(data["trajectories.csv"].splitlines()), 437)
        self.assertEqual(json.loads(data["wake.json"])["steps_per_rev"], 36)
        self.assertEqual(len(list(trajectories(self.case, w))), 4)

    def test_phase_periodicity(self):
        def last(phase):
            config = replace(self.case, secondary=dict(self.case.secondary, phase_deg=phase))
            wake = simulate(dict(self.mean, case=config.data()), 36, 2)
            return wake["stages"][1]["history"][-1]["thrust_N"]
        self.assertAlmostEqual(last(5), last(185), places=8)
        self.assertGreater(abs(last(5)-last(55)), 1.)

    def test_reject_unsettled_and_undersampled(self):
        with self.assertRaisesRegex(ValueError, "converged"):
            simulate({"summary":{"converged":False}})
        with self.assertRaisesRegex(ValueError, "steps"):
            simulate(self.mean, 10, 3)
