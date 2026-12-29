import importlib.util
import unittest

from vortex.convergence import study


def levels():
    result = []
    for i,z in enumerate((-.0066,-.0064,-.00639),1):
        row = dict(preload_rpm=0,solid_axial_m=z,solid_tangent_m=0,solid_radial_m=0,residual=1e-8)
        result.append(dict(size_m=.006/i,identity=dict(density_kg_m3=1600),report=dict(
            nodes=50*i,elements=20*i,mass_kg=.04,solid_case_sha256=str(i),rows=[row])))
    return result


class MeshTests(unittest.TestCase):
    def test_sorted_changes(self):
        r = study(levels()[::-1])
        self.assertTrue(r["trends"][0]["last_step_shrinks"])
        self.assertTrue(r["trends"][0]["monotone"])
        self.assertAlmostEqual(r["trends"][0]["finest_change_pct"],100*.00001/.00639)
        self.assertIsNone(r["rows"][0]["axial_change_pct"])
        self.assertIsNone(r["rows"][1]["radial_change_pct"])
        data = levels()
        data[2]["report"]["rows"][0]["solid_axial_m"] = -.0065
        self.assertFalse(study(data)["trends"][0]["monotone"])

    def test_mixed_inputs(self):
        for change in [dict(size_m=.006),dict(identity=dict(density_kg_m3=1700))]:
            data = levels()
            data[1].update(change)
            with self.assertRaises(ValueError):
                study(data)
        for change in [dict(preload_rpm=500),dict(residual=.1),dict(solid_axial_m=float("nan"))]:
            data = levels()
            data[1]["report"]["rows"][0].update(change)
            with self.assertRaises(ValueError):
                study(data)
        with self.assertRaises(ValueError):
            study(levels()[:2])

    @unittest.skipUnless(importlib.util.find_spec("anvil") and importlib.util.find_spec("scipy"),
                         "optional ANVIL solver")
    def test_independent_assembly(self):
        from vortex.alternate import reference
        from vortex.solid import responses
        from tests.test_solid import block
        case = block(7)
        with self.assertRaisesRegex(ValueError,"Cholesky band"):
            reference(case,1600.,3000.,max_gib=.000001)
        r = reference(case,1600.,3000.)
        primary = responses(case,1600.,[0.,3000.])
        for p,q in zip(primary["rows"],r["rows"],strict=True):
            for key in ("solid_axial_m","solid_radial_m","solid_tangent_m"):
                self.assertAlmostEqual(p[key],q[key],places=10)
            self.assertLess(q["residual"],1.e-7)
