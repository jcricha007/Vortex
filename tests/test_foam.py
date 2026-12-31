import hashlib
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from vortex.case import Case
from vortex.foam import integrate, mesh_report, prepare, run
from vortex.surface import assembly, surface


class RotorSurface(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/hover.json")
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_closed_outward_both_hands(self):
        for sign in (1, -1):
            p, f, info = surface(replace(self.case, rotation=sign))
            a, b, c = p[f].transpose(1, 0, 2)
            self.assertGreater(np.sum(a*np.cross(b, c)), 0)
            edges = np.vstack([f[:, [i, (i+1)%3]] for i in range(3)])
            self.assertEqual(len(np.unique(edges, axis=0)), len(edges))
            self.assertEqual(set(map(tuple, edges)), set(map(tuple, edges[:, ::-1])))
            self.assertGreater(info["volume_m3"], 0)
            self.assertLess(p[0, 1]*sign, 0)
            self.assertGreater(p[0, 2], 0)

    def test_posed_handoff(self):
        c = replace(self.case, blade_count=1, collective_deg=0)
        rows = ["blade,section,point,x_mm,y_mm,z_mm"]
        for j, radius in enumerate((190.5, 1143)):
            for i, (x, z) in enumerate([(150,0), (0,12), (-50,0), (0,-12)]):
                rows.append(f"0,{j},{i},{x},{radius},{z}")
        data = "\n".join(rows).encode()
        csv = self.root / "sections-assembly.csv"
        csv.write_bytes(data)
        record = dict(point_count=4, leading_edge_index=2, trailing_edge_upper_index=0,
                      trailing_edge_lower_index=0)
        (self.root / "manifest.json").write_text(json.dumps(dict(
            type="katana.cad-handoff", schema_version=1, units="mm", collective_deg=0,
            files={csv.name: dict(sha256=hashlib.sha256(data).hexdigest())},
            assembly=dict(blade_count=1, azimuth_deg=0), sections=[record, record])))
        self.assertEqual(len(surface(c, self.root)[1]), 16)
        np.testing.assert_allclose(assembly(c, self.root)[0][-1, 1], [1.143, 0, -.012])
        with self.assertRaisesRegex(ValueError, "hand"):
            assembly(replace(c, rotation=-1), self.root)
        with self.assertRaisesRegex(ValueError, "radius"):
            assembly(replace(c, radius_m=.9), self.root)
        csv.write_bytes(data+b"\n")
        with self.assertRaisesRegex(ValueError, "digest"):
            assembly(c, self.root)

    def test_preparation(self):
        out = self.root / "mrf"
        report = prepare(replace(self.case, rotation=-1), out)
        self.assertEqual((out / "constant/triSurface/rotor.stl").stat().st_size, 84+50*report["triangles"])
        self.assertIn("omega constant -", (out / "constant/MRFProperties").read_text())
        self.assertIn("rotorZone", (out / "system/topoSetDict").read_text())
        for filename in ("U", "k", "omega", "p", "nut"):
            self.assertIn("rotor {", (out / "0" / filename).read_text())
        with self.assertRaises(FileExistsError):
            prepare(self.case, out)
        with self.assertRaisesRegex(ValueError, "isolated"):
            prepare(replace(self.case, secondary={"spacing_R":.5}), out)

    def test_mesh_gate(self):
        log = "cells: 50000\nMin volume = 1e-8.\nMesh OK.\nEnd\n"
        self.assertTrue(mesh_report(log)["accepted"])
        self.assertFalse(mesh_report(log.replace("1e-8", "-1e-8"))["accepted"])
        self.assertFalse(mesh_report("End")["accepted"])
        out = self.root / "rejected"
        prepare(self.case, out)
        calls = []

        def launch(cmd, cwd, stdout, stderr):
            calls.append(cmd[0])
            stdout.write(b"Surface is closed\nrotorZone now size 873\nFailed 2 mesh checks.\n")
            return type("Result", (), dict(returncode=0))

        with patch("vortex.foam.foam_runtime.inspect", return_value={"available": True}), patch(
                "vortex.foam.foam_runtime.argv", side_effect=lambda env, cmd: cmd), patch(
                "vortex.foam.subprocess.run", side_effect=launch), self.assertRaisesRegex(ValueError, "rejected"):
            run(out)
        self.assertEqual(calls[-1], "checkMesh")
        self.assertFalse(json.loads((out / "mesh-report.json").read_text())["accepted"])

    def test_pressure_shear_sign_and_matching(self):
        (self.root/"force.dat").write_text("# header\n10 (0 0 -8) (0 0 -9) (0 0 1)\n")
        (self.root/"moment.dat").write_text("10 0 0 2 0 0 1.5 0 0 0.5\n")
        result = integrate(self.root, replace(self.case, rotation=-1))[0]
        self.assertEqual(result["thrust_N"], 8)
        self.assertEqual(result["shear_N"], -1)
        self.assertEqual(result["shaft_power_W"], 2*self.case.omega)
        (self.root/"moment.dat").write_text("11 0 0 2 0 0 1.5 0 0 0.5\n")
        with self.assertRaisesRegex(ValueError, "unpaired"):
            integrate(self.root, self.case)


class FittedBenchmark(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/hover.json")
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "out"

    def test_exact_reference_and_fresh_zone(self):
        from vortex import hover_mesh
        report = prepare(self.case, self.root)
        self.assertEqual(report["mesh"], "hover-grad32")
        mesh = self.root / "constant/polyMesh"
        self.assertFalse(mesh.exists())
        self.assertIn("wallTraction true", (self.root / "system/controlDict").read_text())
        self.assertIn("nonRotatingPatches (sides)", (self.root / "constant/MRFProperties").read_text())
        hover_mesh.install(self.root, report)
        self.assertEqual({p.name for p in mesh.iterdir()}, set(hover_mesh.LISTS))
        self.assertIn("rotor", (mesh / "boundary").read_text())
        with self.assertRaises(FileExistsError):
            hover_mesh.install(self.root, report)

    def test_other_inputs_use_original_path(self):
        for idx, (case, options) in enumerate([
            (replace(self.case, collective_deg=7), {}),
            (self.case, {"resolution": 9}),
            (self.case, {"mesh": "snappy"}),
        ]):
            out = self.root / str(idx)
            self.assertEqual(prepare(case, out, **options)["mesh"], "snappy")
            self.assertTrue((out / "system/snappyHexMeshDict").exists())
            self.assertIn("linearUpwind", (out / "system/fvSchemes").read_text())

    def test_reject_drift_and_corrupt_mesh(self):
        from vortex import hover_mesh
        report = prepare(self.case, self.root)
        (self.root / "case.json").write_text(json.dumps(replace(self.case, rpm=1200).data()))
        with self.assertRaisesRegex(ValueError, "changed"):
            hover_mesh.install(self.root, report)
        self.assertFalse((self.root / "constant/polyMesh").exists())
        with patch.object(hover_mesh, "DIGEST", "wrong"), self.assertRaisesRegex(ValueError, "digest"):
            hover_mesh.matches(self.case, 8)
