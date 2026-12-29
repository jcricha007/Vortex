import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from vortex.map_source import eligible


class MapSourceTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        path = self.run_dir = Path(temp.name)/"point-004"
        path.mkdir()
        props = dict(cells_per_radius=24,tip_subdivisions=4,density_kg_m3=1.225,blade_count=2,rotation=1)
        self.case = SimpleNamespace(**props,rpm=500,collective_deg=6,tip_mach=.2,axial_m_s=0,
                                    source_notes=["Initial CAD pose abc"],polar_grid={"sha256":"grid"},
                                    stages=lambda:[1])
        (path/"case.json").write_bytes(b"case")
        (path/"rings.csv").write_bytes(
            b"r_over_R,Re,alpha_deg,dT_N,dQ_Nm,polar_limited,axial_m_s,polar_confidence,Cl,Cd\n"
            b"0.5,40000,5,10,1,False,3,0.9,0.5,0.02\n")
        self.raw = (b"r_R,Re,alpha_deg,dT_N,dQ_Nm,covered,confidence_direct,confidence_fine,Cl_fine,Cd_fine\n"
                    b"0.5,40000,5,10,1,True,0.85,0.9000000000000001,0.5,0.02\n")
        (path/"queries.csv").write_bytes(self.raw)
        power = 500*math.pi/30
        summary = dict(converged=True,thrust_N=10.,torque_Nm=1.,shaft_power_W=power,steps=2000)
        (path/"summary.json").write_text(json.dumps(dict(summary=summary)))
        self.row = dict(point=path.name,status="eligible",hash="grid",rpm=500,collective_deg=6,
                        rotation=1,pose="abc",review_strips=0,queries=1,covered=1,steps=2000,
                        tip_mach=.2,min_Re=40000,max_Re=40000,thrust_N=10.,torque_Nm=1.,
                        power_W=power,thrust_per_kW=10000/power,resolution_status=["eligible"]*2,
                        case_sha256=hashlib.sha256(b"case").hexdigest())
        self.data = dict(schema="vortex.hover-map/1",resolutions=["base","fine"],**props)

    def check(self,**updates):
        data = dict(self.data,rows=[dict(self.row,**updates)])
        (self.run_dir.parent/"map.json").write_text(json.dumps(data))
        return eligible(self.run_dir,self.case)

    def test_case_and_results_must_match_for_both_rotation_directions(self):
        self.assertEqual(self.check(),self.row)
        for update in (dict(rotation=-1),dict(steps=1500),dict(torque_Nm=-1.),dict(pose="xyz"),
                       dict(resolution_status=["eligible","review"]),dict(tip_mach=.15),
                       dict(thrust_N=20.,thrust_per_kW=2*self.row["thrust_per_kW"])):
            with self.assertRaises(ValueError):
                self.check(**update)
        self.case.rotation = self.data["rotation"] = -1
        with self.assertRaisesRegex(ValueError,"solved point"):
            self.check(rotation=-1,torque_Nm=-1.)
        path=self.run_dir/"summary.json"
        data=json.loads(path.read_bytes())
        data["summary"]["torque_Nm"]=-1.
        path.write_text(json.dumps(data))
        self.assertEqual(self.check(rotation=-1,torque_Nm=-1.)["rotation"],-1)

    def test_query_digest_and_legacy_ring_check(self):
        digest=hashlib.sha256(self.raw).hexdigest()
        self.assertEqual(self.check(queries_sha256=digest)["queries"],1)
        file=self.run_dir/"queries.csv"
        file.write_bytes(self.raw.replace(b"0.85",b"0.86"))
        with self.assertRaisesRegex(ValueError,"queries"):
            self.check(queries_sha256=digest)
        file.write_bytes(self.raw.replace(b"0.9000000000000001",b"0.8"))
        with self.assertRaisesRegex(ValueError,"strip"):
            self.check()
