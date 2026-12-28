import hashlib
from pathlib import Path
import tempfile
import unittest

import numpy as np

from vortex.case import Case
from vortex.polars import PolarGrid
from vortex.sectionmodel import attach,build


class Network:
    __version__ = "test"

    @staticmethod
    def get_aero_from_coordinates(xy,alpha,Re,model_size,n_crit):
        assert xy[:,0].max()==1.
        shift = .02 if model_size=="small" else 0.
        return dict(CL=alpha*.1+shift,CD=100/Re,analysis_confidence=alpha*0+.81-shift)


class SectionModelTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.dir = self.path/"cad"/"profiles-xy"
        self.dir.mkdir(parents=True)
        self.c = Case.read("examples/propeller.json")
        sections = []
        for i,(radius,chord,_) in enumerate(self.c.sections):
            text = f"x,y,z\n{1000*chord},0,0\n1,1,0\n0,0,0\n1,-1,0\n{1000*chord},0,0\n".encode()
            (self.dir/f"{i:03d}.csv").write_bytes(text)
            sections.append(dict(radius=radius,index=i,chord_mm=1000*chord,
                                 sha256=hashlib.sha256(text).hexdigest()))
        self.req = dict(sections=sections,requested_Re=[1500,6000],requested_alpha_deg=[1,2,3],
                        geometry_hash="f"*64,pose_hash="c"*64)

    def test_grid_and_lower_confidence(self):
        report,checks = build(Network,self.path,self.req,limits=[-2,6])
        self.assertEqual(len(checks),18*len(self.c.sections))
        self.assertEqual(len(checks),report["low_confidence"])
        self.assertEqual(sum(r["requested"] for r in checks),6*len(self.c.sections))
        self.assertAlmostEqual(report["profiles"][0]["max_cl_difference"],.02)
        values = PolarGrid(report["grid"]).evaluate(.8,1500.,0.,2.)
        np.testing.assert_allclose(values,[.2,100/1500,0,.79])
        with self.assertRaisesRegex(ValueError,"pose"):
            attach(self.c,report)

    def test_bounds_and_changed_profile(self):
        for args in (dict(limits=[2,6]),dict(ncrit=0.),dict(models=["small","small"])):
            with self.assertRaises(ValueError):
                build(Network,self.path,self.req,**args)
        (self.dir/"000.csv").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError,"coordinates"):
            build(Network,self.path,self.req)
