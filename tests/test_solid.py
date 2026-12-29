import importlib.util
import hashlib
import json
from itertools import permutations
from pathlib import Path
import tempfile
import unittest
import os

import numpy as np

from vortex.solid import _geometry, _matrix, _strain, compare, responses


def block(n=16):
    """20 mm square cantilever along Y with six straight-sided tetrahedra per cell."""
    from anvil.solids import EDGES, FACES, SolidCase, SolidMesh, SolidSupport, SolidSurfaceLoad
    points, elements = {}, []
    regions = {"ymin":[],"ymax":[]}
    for i in range(n):
        for order in permutations(np.eye(3,dtype=int)):
            corners = 2*(np.vstack([np.zeros(3,dtype=int),np.cumsum(order,axis=0)])+[0,i,0])
            if np.linalg.det(corners[1:]-corners[0])<0:
                corners[[1,2]] = corners[[2,1]]
            cell = [*corners,*[(corners[a]+corners[b])//2 for a,b in EDGES]]
            for face, indices in enumerate(FACES,1):
                for key, position in (("ymin",0),("ymax",2*n)):
                    if all(cell[j][1]==position for j in indices):
                        regions[key].append((len(elements),face))
            elements.append([points.setdefault(tuple(p),len(points)) for p in cell])
    xyz = (np.array(list(points))-[1,0,1])*[.01,.2/n,.01]
    mesh = SolidMesh(nodes=xyz.tolist(),tetrahedra=elements,face_regions=regions)
    return SolidCase(mesh=mesh,supports=[SolidSupport(node=i) for i in mesh.region_nodes("ymin")],
                     surface_loads=[SolidSurfaceLoad(region="ymax",total_force_n=(0.,0.,-10.))])


class AuditTests(unittest.TestCase):
    def test_stale_or_combined_transfer(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/"solid-case.json").write_bytes(b"test")
            for schema in ("1","2"):
                (d/"transfer.json").write_text('{"schema":"vortex.anvil/'+schema+'","solid_case_sha256":"bad"}')
                with self.assertRaisesRegex(ValueError,"aero-only"):
                    compare(d,d,d,1600,[0.])

    @unittest.skipUnless(os.getenv("VORTEX_SOLID_TRANSFER"),"full ANVIL solid benchmark")
    def test_paired_mesh(self):
        transfer=Path(os.environ["VORTEX_SOLID_TRANSFER"])
        if os.getenv("VORTEX_SOLID_RESULT"):
            from vortex.anvil import read_run
            folder=Path(os.environ["VORTEX_SOLID_RESULT"])
            r=json.loads((folder/"comparison.json").read_bytes())
            self.assertEqual(r["solid_case_sha256"],hashlib.sha256((transfer/"solid-case.json").read_bytes()).hexdigest())
            meta=read_run(Path(os.environ["VORTEX_ANVIL_RUN"]),1,1)[-1]
            self.assertEqual(meta["inputs_sha256"],r["inputs_sha256"])
            self.assertEqual(r["density_kg_m3"],1600)
            for i,row in enumerate(r["rows"],1):
                self.assertEqual(row["volume"],f"response-{i:02d}.vtu")
                self.assertEqual(hashlib.sha256((folder/row["volume"]).read_bytes()).hexdigest(),row["volume_sha256"])
        else:
            r=compare(Path(os.environ["VORTEX_ANVIL_RUN"]), Path(os.environ["VORTEX_KATANA_EXPORT"]),
                      transfer,1600,[0,1500,3000])
        self.assertEqual([p["preload_rpm"] for p in r["rows"]],[0,1500,3000])
        self.assertEqual(len(r["rows"]),3)
        self.assertLess(abs(r["rows"][-1]["solid_axial_m"]),abs(r["rows"][0]["solid_axial_m"]))
        self.assertTrue(all(p["residual"]<1e-5 for p in r["rows"]))


@unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("scipy"),
                     "requires ANVIL and SciPy")
class SolidTests(unittest.TestCase):
    def test_element_agrees_with_anvil(self):
        from anvil.solids import GAUSS, gradients, strain_vector
        case = block(2)
        x = np.array(case.mesh.nodes)
        ids,g,w = next(_geometry(case.mesh))
        u = np.random.default_rng(13).normal(size=(10,3))
        for j,point in enumerate(GAUSS):
            _,grad,det = gradients(x[ids[0]],point)
            np.testing.assert_allclose(g[0,j],grad,atol=1e-12)
            self.assertAlmostEqual(w[0,j],det/24)
            np.testing.assert_allclose(_strain(g)[0,j]@u.ravel(),strain_vector(u,grad))
        matrix = _matrix(case,np.ones(x.size,bool))
        np.testing.assert_allclose((matrix-matrix.T).data,0,atol=1e-5)
        self.assertLess(np.linalg.norm(matrix@np.ones(x.size)),1e-4)

    def test_tip_load_and_prestress(self):
        result = responses(block(),1600,[0,1500,3000])
        self.assertAlmostEqual(result["mass_kg"],1600*.02**2*.4)
        zero,half,full = result["rows"]
        inertia = .02**4/12
        reference = 10*.4**3/(3*70e9*inertia)
        self.assertAlmostEqual(zero["solid_axial_m"]/reference,1,delta=.04)
        self.assertLess(full["solid_axial_m"],half["solid_axial_m"])
        self.assertLess(half["solid_axial_m"],zero["solid_axial_m"])
        self.assertAlmostEqual(full["centrifugal_N"],4*half["centrifugal_N"])
        self.assertAlmostEqual(full["centrifugal_N"],result["mass_kg"]*.2*(100*np.pi)**2)
        self.assertLess(full["residual"],1e-7)
        self.assertAlmostEqual(zero["aero_work_J"],5*zero["solid_axial_m"])

    @unittest.skipUnless(importlib.util.find_spec("vtk"),"optional 3D response")
    def test_response_round_trip(self):
        from vtk.util.numpy_support import vtk_to_numpy
        from vortex.displacement import write_response
        from vortex.view import ResponseView,load,vtk
        from vortex.solid import _tip
        case=block(6)
        frames=[]
        report=responses(case,1600,[0,1500],capture=lambda *args:frames.append(args))
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"volume.vtu"
            mesh,rpm,u,pre=frames[-1]
            write_response(path,mesh,rpm,u,pre,3000)
            with self.assertRaises(ValueError):
                write_response(path,mesh,rpm,u,pre,3000)
            volume=load(path)
            self.assertIsNone(volume.velocity)
            self.assertEqual(volume.mesh.GetCellType(0),vtk.VTK_QUADRATIC_TETRA)
            self.assertEqual(volume.mesh.GetNumberOfPoints(),len(mesh.nodes))
            data=volume.mesh.GetPointData()
            np.testing.assert_allclose(vtk_to_numpy(data.GetArray("aero_increment_m")),u)
            np.testing.assert_allclose(vtk_to_numpy(data.GetArray("centrifugal_preload_m")),pre)
            self.assertAlmostEqual(_tip(mesh)@vtk_to_numpy(data.GetArray("axial_mm")),
                                   report["rows"][-1]["solid_axial_m"]*1000)
            view=ResponseView(volume,5,"axial_mm",True)
            try:
                original=vtk_to_numpy(view.skin.GetPoints().GetData())
                displacement=vtk_to_numpy(view.skin.GetPointData().GetArray("aero_increment_m"))
                warped=vtk_to_numpy(view.warp.GetOutput().GetPoints().GetData())
                np.testing.assert_allclose(warped,original+5*displacement,atol=1e-8)
                self.assertIn("5x",view.caption.GetInput())
            finally:
                view.win.Finalize()
