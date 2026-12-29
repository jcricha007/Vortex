import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from vortex.case import Case
from vortex.low_re import direct,grids,incidence,sparse_reference
from vortex.reynolds import metrics


class Provider:
    __version__ = "test"

    @staticmethod
    def get_aero_from_coordinates(xy,alpha,Re,model_size,n_crit):
        # Nonlinear in both coordinates with different model and transition offsets.
        lift = .01*alpha**2+.1*np.log(Re/2500)**2+float(model_size=="small")*.2
        return dict(CL=lift,CD=.02+.001*alpha**2+.001*n_crit,
                    analysis_confidence=np.full_like(alpha,.96 if model_size=="medium" else .87))


class LowReTests(unittest.TestCase):
    def test_incidence_extension_preserves_reference_nodes(self):
        self.assertEqual(incidence((-8,16),6)[4:],incidence((-6,16),6))
        self.assertEqual(incidence((-8,16),6)[::2],list(range(-8,17)))
        for bounds,n in [((-5,16),6),((-8.5,16),6),((-8,15),6),((-90,90),18)]:
            with self.assertRaises(ValueError):
                incidence(bounds,n)

    def test_reference_stays_separate(self):
        rows = sparse_reference(Provider,Case.read("examples/hover.json"),9.)
        self.assertEqual(len(rows),14)
        self.assertEqual({r["method"] for r in rows},{"reported","plot"})
        self.assertTrue(all(r["error"]==r["predicted"]-r["measured"] for r in rows))
        self.assertEqual([r["measured"] for r in rows[:7]],[r["measured"] for r in rows[7:]])

    def test_exact_two_axis_queries_and_independent_models(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            d = folder/"cad"/"profiles-xy"
            d.mkdir(parents=True)
            raw = b"x,y,z\n10,0,0\n5,1,0\n0,0,0\n5,-1,0\n10,0,0\n"
            sections = []
            for k,r in enumerate((.1,1.)):
                (d/f"{k:03d}.csv").write_bytes(raw)
                sections.append(dict(radius=r,index=k,chord_mm=10,sha256=hashlib.sha256(raw).hexdigest()))
            request = dict(requested_Re=np.geomspace(2500.,90000.,31).tolist(),
                           requested_alpha_deg=np.linspace(-6,16,45).tolist(),sections=sections,
                           geometry_hash="a"*64)
            a,b = grids(Provider,folder,request)
            self.assertNotEqual(a["grid"]["sha256"],b["grid"]["sha256"])
            self.assertAlmostEqual(b["grid"]["rows"][3][4]-a["grid"]["rows"][3][4],.2)
            rings = dict(r_over_R=[.4,.8,.9],Re=[28500.,5200.,2000.],alpha_deg=[6.4,2.6,3.],
                         dT_N=[1.,3.,1.],dQ_Nm=[.2,.1,.3])
            rows = direct(Provider,folder,a,rings)
            self.assertAlmostEqual(rows[0]["Cl_direct"],.01*6.4**2+.1*np.log(28500./2500)**2)
            self.assertAlmostEqual(rows[0]["confidence_direct"],.87)
            self.assertIsNone(rows[2]["Cd_direct"])
            result = metrics(rows)
            self.assertEqual(result["covered"],2)
            self.assertLess(result["Cl_mae_fine"],result["Cl_mae_coarse"])
            self.assertLess(result["Cd_mae_fine"],result["Cd_mae_coarse"])
            (d/"000.csv").write_bytes(raw+b"\n")
            with self.assertRaisesRegex(ValueError,"Changed section"):
                direct(Provider,folder,a,rings)
