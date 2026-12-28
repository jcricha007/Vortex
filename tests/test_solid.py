import importlib.util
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
        r=compare(Path(os.environ["VORTEX_ANVIL_RUN"]), Path(os.environ["VORTEX_KATANA_EXPORT"]),
                  Path(os.environ["VORTEX_SOLID_TRANSFER"]),1600,[0,1500,3000])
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
