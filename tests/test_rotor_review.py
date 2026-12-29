import hashlib
import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

from tests.test_solid import block
from vortex.rotor_review import cuts, fields


class SectionTests(unittest.TestCase):
    def test_root_force_and_moment_shift_to_two_cuts(self):
        # Outboard forces at y=2 and y=3 plus one directly at the root.
        x = np.array([[0.,1.,0.],[0.,2.,0.],[0.,3.,0.]])
        f = np.array([[0.,1.,0.],[0.,0.,5.],[2.,0.,4.]])
        root = dict(root_m=[0.,1.,0.],blade=1,combined=dict(radial_N=1.,tangential_N=-2.,
                    axial_N=9.,torsion_Nm=0.,flap_Nm=-13.,edge_Nm=-4.))
        rows = cuts(x[::-1],f[::-1],root,3)
        self.assertEqual(rows[1]["axial_N"],4.)
        self.assertEqual(rows[1]["flap_Nm"],-4.)
        self.assertEqual(rows[1]["edge_Nm"],-2.)
        self.assertTrue(all(rows[-1][k]==0 for k in root["combined"]))
        root["combined"]["radial_N"] = 0.
        with self.assertRaisesRegex(ValueError,"disagrees"):
            cuts(x,f,root,3)

    def test_stale_field_refused_before_parsing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"changed.npz"
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError,"Changed static"):
                fields(path,None,{"field_sha256":"bad"},None)

    @unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("vtk"),
                         "requires ANVIL and VTK")
    def test_combined_response_units_and_vectors(self):
        from vortex.displacement import write_fields
        from vortex.view import ResponseView, load
        from vtk.util.numpy_support import vtk_to_numpy
        case = block(2)
        x = np.array(case.mesh.nodes)
        u = x*.002
        f = np.zeros_like(x)
        fixed = sorted(s.node for s in case.supports)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"field.npz"
            np.savez(path,displacement_m=u,root_node=fixed,reaction_N=f[fixed])
            rec = dict(field_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                       max_displacement_m=max(np.linalg.norm(u,axis=1)),applied=[0.]*6,
                       reactions=[0.]*6,half_work_J=0.)
            with self.assertRaisesRegex(ValueError,"root"):
                fields(path,case,rec,f)
            u[fixed]=0.
            np.savez(path,displacement_m=u,root_node=fixed,reaction_N=f[fixed])
            rec["field_sha256"]=hashlib.sha256(path.read_bytes()).hexdigest()
            vectors = fields(path,case,rec,f)
            vtkfile=Path(tmp)/"combined.vtu"
            write_fields(vtkfile,case.mesh,dict(applied_force_N=f,**vectors),
                         dict(linear_magnitude_mm=1000*np.linalg.norm(u,axis=1),
                              reaction_magnitude_N=f[:,0],force_magnitude_N=f[:,1]),
                         dict(blade=1,rpm=500,review_large_motion=1))
            volume = load(vtkfile)
            view = ResponseView(volume,1.,offscreen=True)
            try:
                self.assertEqual(view.bar.GetTitle(),"mm")
                self.assertEqual(view.field,"linear_magnitude_mm")
                np.testing.assert_allclose(vtk_to_numpy(view.mesh.GetPointData().GetArray("linear_displacement_m")),u)
                view.field = "reaction_magnitude_N"
                view.update()
                self.assertEqual(view.bar.GetTitle(),"N")
                self.assertIn("Root reaction",view.caption.GetInput())
            finally:
                view.win.Finalize()
