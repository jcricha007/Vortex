import hashlib
import json
import os
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from vortex.anvil import export, read_run, verify_cad
from vortex.case import Case
from vortex.output import records
from vortex.solver import Run
from vortex.transfer import balance, distribute, in_frame


class TransferTests(unittest.TestCase):
    def test_shifted_stage_and_reflection(self):
        rows = [dict(x_m=.4, y_m=0, z_m=.15, Fx_N=0, Fy_N=-2, Fz_N=-5)]
        p, f = in_frame(rows, [0, 0, .15], True)
        np.testing.assert_allclose(p, [[0, .4, 0]])
        np.testing.assert_allclose(f, [[2, 0, 5]])
        np.testing.assert_allclose(np.cross(p, f), [[2, 0, -.8]])
        p, f = in_frame(rows, [0, 0, .15], False)
        np.testing.assert_allclose(np.cross(p, f), [[.3, 2, -.8]])

    def test_off_surface_translation_and_support_exclusion(self):
        p = np.array([[.2, .25, .01], [.21, .28, -.02]])
        f = np.array([[1., 2., 3.], [1., -1., -3.]])
        nodes = np.array([[.2, .25, 0], [.1, .1, 0], [.1, .4, 0], [.4, .1, 0], [.4, .4, 0]])
        applied, patches = distribute(p, f, nodes, range(1, 5), .5)
        self.assertEqual(len(patches), 2)
        self.assertTrue(np.all(applied[0] == 0))
        np.testing.assert_allclose(applied.sum(axis=0), [2, 1, 0], atol=1e-12)
        np.testing.assert_allclose(np.cross(nodes, applied).sum(axis=0),
                                   np.cross(p, f).sum(axis=0), atol=1e-12)
        applied[1, 2] += .01
        applied[2, 2] -= .01
        with self.assertRaisesRegex(ValueError, "moments"):
            balance(p, f, nodes, applied)

    def test_out_of_range_ill_conditioned_and_extrapolated(self):
        p, f = [[0, 0, 0]], [[0, 0, 3]]
        nodes = [[1, 0, 0], [1, 1, 0], [1, 0, 1]]
        for limit in (float("inf"), 0, -1, float("nan")):
            with self.assertRaisesRegex(ValueError, "distance"):
                distribute(p, f, nodes, range(3), limit)
        with self.assertRaisesRegex(ValueError, "Nearest"):
            distribute(p, f, nodes, range(3), .01)
        with self.assertRaisesRegex(ValueError, "collinear"):
            distribute(p, f, [[i, 0, 0] for i in range(3)], range(3), 3)
        with self.assertRaisesRegex(ValueError, "amplification"):
            distribute([[10, 0, 0]], f, nodes, range(3), 12)

    def test_cad_identity_and_pose(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            (folder / "cad").mkdir()
            def write(filename, obj):
                (folder / filename).write_text(json.dumps(obj), encoding="utf-8")
            (folder / "cad/geometry.step").write_bytes(b"test payload")
            sha = hashlib.sha256(b"test payload").hexdigest()
            case = replace(Case.read("examples/hover.json"),
                           source_notes=["KATANA test geometry abc", "Initial CAD pose xyz"])
            write("case.json", case.data())
            fields = dict(geometry_hash="abc", cad_pose_hash="xyz")
            write("katana.json", dict(schema="vortex.katana/1", step_sha256=sha,
                                      root_offset_mm=0, precone_deg=0, **fields))
            write("cad/manifest.json", dict(type="katana.cad-handoff", units="mm", collective_deg=case.collective_deg,
                                            assembly=dict(blade_count=case.blade_count, azimuth_deg=case.phase_deg,
                                                          root_offset_mm=0, precone_deg=0),
                                            files={"geometry.step": dict(sha256=sha)}, **fields))
            source = dict(step_sha256=sha, geometry=dict(step_units="mm"))
            self.assertEqual(verify_cad(folder, replace(case, rpm=1300), source)["step_sha256"], sha)
            for change in [dict(phase_deg=1), dict(collective_deg=6), dict(source_notes=[]), dict(rotation=-1)]:
                with self.assertRaisesRegex(ValueError, "pose"):
                    verify_cad(folder, replace(case, **change), source)
            with self.assertRaisesRegex(ValueError, "STEP"):
                verify_cad(folder, case, dict(source, step_sha256="stale"))
            (folder / "cad/geometry.step").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "STEP"):
                verify_cad(folder, case, source)


class RunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        case = replace(Case.read("examples/coaxial.json"), cells_per_radius=8, phase_deg=0,
                       secondary=dict(spacing_R=.35, rotation=-1, blade_count=3, phase_deg=47, root_cutout=.21))
        cls.files = records(Run(case).solve())

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.run_dir = Path(temp.name)
        for name, value in self.files.items():
            (self.run_dir / name).write_text(value, encoding="utf-8")

    def test_stage_and_blade_selection(self):
        rotor, origin, rows, report = read_run(self.run_dir, 2, 3)
        self.assertAlmostEqual(origin[2], .35 * rotor.radius_m)
        self.assertEqual({(r["stage"], r["blade"]) for r in rows}, {(2, 3)})
        self.assertAlmostEqual(sum(r["Fz_N"] for r in rows), -report["stages"][1]["thrust_N"] / 3)
        self.assertAlmostEqual(sum(r["x_m"]*r["Fy_N"] - r["y_m"]*r["Fx_N"] for r in rows),
                               -report["stages"][1]["torque_Nm"] / 3)
        with self.assertRaisesRegex(ValueError, "blade"):
            read_run(self.run_dir, 2, 4)
        with self.assertRaisesRegex(ValueError, "Stage"):
            read_run(self.run_dir, 0)

    def test_reject_stale_strips_and_case(self):
        (self.run_dir / "blade-strips.csv").write_text("stale", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "strips"):
            read_run(self.run_dir)
        case = json.loads(self.files["case.json"])
        case["collective_deg"] += 1
        (self.run_dir / "case.json").write_text(json.dumps(case), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "pitch"):
            read_run(self.run_dir)

    def test_reject_unconverged(self):
        summary = json.loads(self.files["summary.json"])
        summary["summary"]["converged"] = False
        (self.run_dir / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "converged"):
            read_run(self.run_dir)

    def test_reject_mixed_run_inputs(self):
        case = json.loads(self.files["case.json"])
        case["density_kg_m3"] *= .9
        (self.run_dir / "case.json").write_text(json.dumps(case), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "changed since export"):
            read_run(self.run_dir)

    def test_anvil_template_and_supports(self):
        try:
            from anvil.solids import SolidCase, SolidMesh, EDGES
        except ImportError:
            self.skipTest("Optional ANVIL structural application")
        corners = np.array([[-2., -1., -1.], [2., 0., 0.], [-2., 1., -1.], [-2., 0., 1.]])
        nodes = corners.tolist() + [((corners[a] + corners[b]) / 2).tolist() for a, b in EDGES]
        mesh = SolidMesh(nodes=nodes, tetrahedra=[tuple(range(10))],
                         face_regions={"root": [(0, 4)], "blade": [(0, 1), (0, 2), (0, 3)]})
        mesh_file = self.run_dir / "mesh.json"
        mesh_file.write_text(mesh.model_dump_json(), encoding="utf-8")
        args = dict(run=self.run_dir, blade=1, region="blade", vortex_frame=True, max_distance=3.)
        first, second = self.run_dir / "one", self.run_dir / "two"
        with self.assertRaisesRegex(ValueError, "young-pa"):
            export(**args, mesh=mesh_file, out=first, support="root")
        self.assertFalse(first.exists())
        audit = export(**args, mesh=mesh_file, out=first, support="root", young_pa=9e9, poisson=.25)
        self.assertEqual(audit["supported_nodes"], 6)
        self.assertLessEqual(audit["loaded_nodes"], 4)
        self.assertLess(audit["balance"]["max_moment_error_Nm"], 1e-9)
        payload = (first / "solid-case.json").read_bytes()
        self.assertEqual(hashlib.sha256(payload).hexdigest(), audit["solid_case_sha256"])
        case = SolidCase.model_validate_json(payload)
        self.assertFalse({f.node for f in case.forces} & {s.node for s in case.supports})
        with self.assertRaisesRegex(ValueError, "unloaded"):
            export(**args, template=first / "solid-case.json", out=second)
        template = self.run_dir / "template.json"
        template.write_text(case.model_copy(update={"forces": []}).model_dump_json(), encoding="utf-8")
        export(**args, template=template, out=second)
        self.assertEqual(case, SolidCase.model_validate_json((second / "solid-case.json").read_bytes()))
        third = self.run_dir / "combined"
        with self.assertRaisesRegex(ValueError, "density"):
            export(**args, template=template, out=third, gravity=[0, 0, -9.8])
        combined = export(**args, template=template, out=third, body_density=100.,
                          acceleration=[1, 0, 0], angular_accel=-2.)
        self.assertEqual(combined["aerodynamic_balance"], audit["balance"])
        self.assertEqual(combined["body"]["supported_body_nodes"], 6)
        self.assertLess(combined["balance"]["max_force_error_N"], 1e-6)
        with self.assertRaisesRegex(ValueError, "unused"):
            export(**args, template=template, out=second)


@unittest.skipUnless(os.getenv("VORTEX_ANVIL_MESH"), "Set native helicopter mesh, run and KATANA export")
class NativeHandoffTests(unittest.TestCase):
    def test_helicopter_step(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp) / "verified"
            audit = export(Path(os.environ["VORTEX_ANVIL_RUN"]), folder,
                           mesh=Path(os.environ["VORTEX_ANVIL_MESH"]),
                           katana=Path(os.environ["VORTEX_KATANA_EXPORT"]),
                           support="ymin", young_pa=70e9, poisson=.30, max_distance=.010)
            self.assertEqual(json.loads((folder / "transfer.json").read_text(encoding="utf-8")), audit)
            self.assertEqual(audit["element_type"], "C3D10")
            self.assertGreater(audit["loaded_nodes"], 0)
            self.assertLess(audit["balance"]["max_force_error_N"], 1e-9)
            self.assertLess(audit["balance"]["max_moment_error_Nm"], 1e-9)
