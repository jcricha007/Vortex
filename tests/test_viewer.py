"""Optional VTK tests exercise actual readers and filters without requiring a screen."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

from vortex.output import vtk as meridian_file

if importlib.util.find_spec("vtk"):
    from vortex.volume import array, load, vtk
    from vortex.view import View


@unittest.skipUnless(importlib.util.find_spec("vtk"), "Install vtk for 3D integration tests")
class ViewerTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_rotating_basis(self):
        grid = np.ones((2,3))
        field = dict(z_m=[-1,0,1], r_m=[.5,1.5], axial_m_s=grid*4,
                     radial_m_s=grid*2, swirl_m_s=grid*3, pressure_Pa=grid*5)
        (self.root / "field.vtk").write_text(meridian_file(field))
        v = load(self.root)
        pts = v.mesh.GetPointData()
        i = 24*9+3
        np.testing.assert_allclose(v.mesh.GetPoint(i), [0,.5,-1], atol=1e-6)
        np.testing.assert_allclose(pts.GetVectors().GetTuple(3), [2,3,4])
        np.testing.assert_allclose(pts.GetVectors().GetTuple(i), [-3,2,4])
        self.assertAlmostEqual(pts.GetArray("speed_m_s").GetValue(i), np.sqrt(29), places=5)
        self.assertEqual(pts.GetArray("pressure_Pa").GetValue(i), 5)

    def test_native_volume(self):
        from vortex.profile import profile
        grid = vtk.vtkImageData()
        grid.SetDimensions(4,4,4)
        grid.SetOrigin(-1.5,-1.5,-1.5)
        xyz = np.array([grid.GetPoint(i) for i in range(grid.GetNumberOfPoints())])
        grid.GetPointData().SetVectors(array("U", xyz+[2,1,0]))
        grid.GetCellData().AddArray(array("p", np.arange(grid.GetNumberOfCells())))
        file = self.root / "test.vti"
        writer = vtk.vtkXMLImageDataWriter()
        writer.SetFileName(str(file))
        writer.SetInputData(grid)
        self.assertTrue(writer.Write())
        data = load(file)
        profile_rows = profile(data, [-2,0,0], [2,0,0], 5)
        self.assertEqual([r["valid"] for r in profile_rows], [False, True, True, True, False])
        self.assertIsNone(profile_rows[0]["field_p"])
        self.assertEqual(profile_rows[2]["velocity_x_m_s"], 2)
        self.assertEqual(profile_rows[3]["velocity_x_m_s"], 3)
        with self.assertRaises(ValueError):
            profile(data, [0,0,0], [0,0,0], 5)
        self.assertIsNone(data.case)
        self.assertEqual(data.mesh.GetNumberOfPoints(), 64)
        self.assertIn("p", data.fields)
        self.assertNotIn("pressure_Pa", data.fields)
        speeds = data.mesh.GetPointData().GetArray("speed_m_s")
        self.assertNotEqual(speeds.GetValue(0), speeds.GetValue(3))
        view = View(data, True)
        view.axis, view.position, view.field = 0, 0., "p"
        view.update()
        view.vectors()
        view.contour()
        for actor in (view.sheet, view.glyph, view.iso):
            self.assertGreater(actor.GetMapper().GetInput().GetNumberOfPoints(), 0)
        view.win.Finalize()

    def test_openfoam_time_and_cell_fields(self):
        # Minimal serial cube fixture. File interchange only, no solver execution.
        (self.root / "cube.foam").touch()
        mesh = self.root / "constant/polyMesh"
        mesh.mkdir(parents=True)
        (self.root / "1").mkdir()
        (self.root / "system").mkdir()

        def write(path, kind, body):
            path.write_text(f"FoamFile\n{{\n version 2.0;\n format ascii;\n class {kind};\n"
                            f" object {path.name};\n}}\n{body}\n", newline="\n")

        write(self.root/"system/controlDict", "dictionary", "application simpleFoam;")
        write(mesh/"points", "vectorField", """8
(
(0 0 0)
(1 0 0)
(1 1 0)
(0 1 0)
(0 0 1)
(1 0 1)
(1 1 1)
(0 1 1)
)""")
        write(mesh/"faces", "faceList", """6
(
4(0 3 2 1)
4(4 5 6 7)
4(0 1 5 4)
4(1 2 6 5)
4(2 3 7 6)
4(3 0 4 7)
)""")
        write(mesh/"owner", "labelList", "6\n(\n0\n0\n0\n0\n0\n0\n)")
        write(mesh/"neighbour", "labelList", "0\n(\n)")
        write(mesh/"boundary", "polyBoundaryMesh",
              "1\n(\nouter\n{\n type patch;\n nFaces 6;\n startFace 0;\n}\n)")
        write(self.root/"1/U", "volVectorField",
              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 3 4);\n"
              "boundaryField { outer { type zeroGradient; } }")
        data = load(self.root/"cube.foam")
        self.assertEqual(data.mesh.GetNumberOfCells(), 1)
        self.assertEqual(data.mesh.GetPointData().GetArray("speed_m_s").GetRange(), (5.,5.))
        self.assertIn("time 1", data.source)

    def test_reject_unmeshed(self):
        (self.root / "rotor.foam").touch()
        with self.assertRaisesRegex(ValueError, "no serial mesh"):
            load(self.root)

    def test_prepared_assembly_and_changed_stl(self):
        from vortex.case import Case
        from vortex.geometry import prepare
        from vortex.view import BladeView
        report, _, files = prepare(Case.read("examples/coaxial.json"))
        for name, data in files.items():
            (self.root/name).write_bytes(data if isinstance(data,bytes) else data.encode())
        view = BladeView(self.root, True)
        self.assertEqual(len(view.blades), 2)
        self.assertEqual(view.blades[0].GetMapper().GetInput().GetNumberOfCells(),
                         report["stages"][0]["triangles"])
        view.win.Finalize()
        (self.root/"rotor-1.stl").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "changed"):
            BladeView(self.root, True)
