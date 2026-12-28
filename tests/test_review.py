import json
from pathlib import Path
import tempfile
import unittest

from dataclasses import replace
from vortex.case import Case
from vortex.output import records
from vortex.review import build
from vortex.solver import Run


class ReviewTests(unittest.TestCase):
    def test_steady_and_matching_structures_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            case = replace(Case.read("examples/hover.json"),cells_per_radius=8)
            result = Run(case).solve()
            for name,txt in records(result).items():
                (run/name).write_bytes(txt.encode())
            review = build(run)
            self.assertEqual(review["summary"]["thrust_N"],result["summary"]["thrust_N"])
            self.assertEqual(len(review["stages"][0]["rings"]["Re"]),len(result["rings"]["Re"]))
            path = run/"comparison.json"
            solid = dict(schema="vortex.solid-comparison/1",aero_rpm=case.rpm,inputs_sha256=review["inputs_sha256"],
                         rows=[dict(preload_rpm=0.,solid_axial_m=.001,beam_axial_m=.001,
                                    solid_tangent_m=.0,beam_tangent_m=.0)])
            path.write_text(json.dumps(solid))
            self.assertEqual(build(run,path)["solid"],solid)
            solid["inputs_sha256"]["rings.csv"]="0"*64
            path.write_text(json.dumps(solid))
            with self.assertRaisesRegex(ValueError,"exact"):
                build(run,path)
            (run/"summary.json").write_bytes((run/"summary.json").read_bytes()+b" ")
            with self.assertRaises(ValueError):
                build(run)
