import hashlib
import io
import json
import unittest
import zipfile
from dataclasses import replace

import numpy as np

from vortex.case import Case
from vortex.geometry import bundle, inspect_skin, prepare
from vortex.surface import surface


class PreparationTests(unittest.TestCase):
    def setUp(self):
        self.case = Case.read("examples/hover.json")

    def test_closed_skin_and_matched_caps(self):
        result, preview, files = prepare(self.case)
        info = result["stages"][0]
        self.assertTrue(info["closed_oriented"])
        self.assertAlmostEqual(info["volume_m3"], .005644543163, places=10)
        self.assertLess(info["max_length_to_altitude"], 200)
        self.assertEqual(files["assembly.stl"], files["rotor-1.stl"])
        self.assertEqual(len(preview), 1)
        self.assertAlmostEqual(info["projected_solidity"], 2*.1905*(1-1/6)/(np.pi*1.143))

    def test_topology_and_precision(self):
        p, f, _ = surface(self.case)
        for bad in (f[:-2], f[:,::-1], np.vstack([f, f[:2]])):
            with self.assertRaises(ValueError):
                inspect_skin(p, bad, 2)
        p[0] = p[1] + 1.e-15
        with self.assertRaisesRegex(ValueError, "Coincident"):
            inspect_skin(p, f, 2)

    def test_coaxial_bundle(self):
        c = Case.read("examples/coaxial.json")
        report, preview, files = prepare(c)
        self.assertAlmostEqual(report["axial_envelope_gap_m"],.36730153,places=6)
        self.assertEqual(len(preview), 2)
        self.assertGreater(np.min(np.asarray(preview[1])[:,:,2]), .30)
        with zipfile.ZipFile(io.BytesIO(bundle(files))) as z:
            self.assertEqual(Case.parse(json.loads(z.read("case.json"))), c)
            self.assertEqual(hashlib.sha256(z.read("assembly.stl")).hexdigest(), report["assembly_sha256"])
            self.assertEqual(len(z.read("assembly.stl")), 84+50*sum(r["triangles"] for r in report["stages"]))

    def test_overlap_warning(self):
        wide = replace(self.case, sections=((.4,.5,0),(1,.5,0)), collective_deg=45,
                       secondary={"spacing_R":.15})
        report, _, _ = prepare(wide)
        self.assertLess(report["axial_envelope_gap_m"], 0)
        self.assertTrue(any("overlap" in msg for msg in report["warnings"]))

    def test_station_coincides_with_regular_sample(self):
        c = replace(self.case, sections=((.2,.19,0),(.4,.18,0),(1,.15,0)))
        self.assertEqual(prepare(c)[0]["stages"][0]["triangles"],9592)
