from dataclasses import replace
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from vortex.case import Case
from vortex.reynolds import audit, coarse_table, metrics, refine
from vortex.sectionmodel import build


class Curve:
    __version__ = "test"

    @staticmethod
    def get_aero_from_coordinates(xy,alpha,Re,model_size,n_crit):
        t = np.log2(Re/10000)
        return dict(CL=.1*alpha+.1*t*t, CD=.02+.02*t*t,
                    analysis_confidence=.7+.12*(t-1)**2)


class ReynoldsTests(unittest.TestCase):
    def test_distinct_levels_and_bounds(self):
        req = {"requested_Re":[1234,5678,22222]}
        values = refine(req,4)["requested_Re"]
        self.assertEqual(values[::4],req["requested_Re"])
        self.assertAlmostEqual(values[2],np.sqrt(1234*5678))
        for bad in (True,1,7,2.5):
            with self.assertRaises(ValueError):
                refine(req,bad)
        for bad in ([10,10],[1],[-1,2],list(range(1,10))):
            with self.assertRaises(ValueError):
                refine(dict(requested_Re=bad),4)

    def test_same_flow_comparison_and_confidence(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)
            d=folder/"cad"/"profiles-xy"
            d.mkdir(parents=True)
            raw=b"x,y,z\n10,0,0\n5,1,0\n0,0,0\n5,-1,0\n10,0,0\n"
            profiles=[]
            for k,r in enumerate((.1,1.)):
                (d/f"{k:03d}.csv").write_bytes(raw)
                profiles.append(dict(radius=r,index=k,chord_mm=10,sha256=hashlib.sha256(raw).hexdigest()))
            req=dict(requested_Re=[10000,40000],requested_alpha_deg=[0,2],geometry_hash="a"*64,
                     sections=profiles)
            model,_=build(Curve,folder,refine(req,2))
            table=coarse_table(model,req["requested_Re"])
            case=replace(Case.read("examples/hover.json"),polar_grid=model["grid"])
            rings=dict(r_over_R=[.4,.95,.8],Re=[20000.,40000.,7000.],alpha_deg=[1.,2.,1.],
                       dT_N=[1.,3.,-1.],dQ_Nm=[0.,0.,0.])
            rows=audit(Curve,folder,model,table,case,rings)
            self.assertAlmostEqual(rows[0]["Cl_direct"],.2)
            self.assertAlmostEqual(rows[0]["Cl_fine"],.2)
            self.assertAlmostEqual(rows[0]["Cl_coarse"],.3)
            self.assertIsNone(rows[-1]["Cd_direct"])
            m=metrics(rows)
            self.assertEqual(m["covered"],2)
            self.assertEqual(m["missed_low_coarse"],1)
            self.assertEqual(m["missed_low_fine"],0)
            self.assertAlmostEqual(m["Cd_mae_fine"],0.)
            self.assertAlmostEqual(m["review_dT_N_share"],.4)
            self.assertIsNone(m["review_dQ_Nm_share"])
            self.assertAlmostEqual(m["below_10k_dT_N_share"],.2)
            self.assertIsNone(metrics(rows[2:])["Cl_mae_fine"])
            with self.assertRaisesRegex(ValueError,"matching"):
                audit(Curve,folder,model,table,replace(case,polar_grid=table),rings)
