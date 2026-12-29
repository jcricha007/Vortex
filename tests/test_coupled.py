from dataclasses import replace
import json
from pathlib import Path
import unittest

import numpy as np

from vortex.case import Case
from vortex.coupled import CoupledRun,analyze,forces
from vortex.disk import Disk
from vortex.solver import Run


def trial():
    c = replace(Case.read("examples/hover.json"),cells_per_radius=8,rpm=650,wake_enabled=False)
    d = Disk(c)
    shape = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*[.045,.006]
    ref = dict(case=c,span=np.array([c.root*c.radius_m,c.radius_m]),profiles=np.stack((shape,shape)),
               quarter=np.array([[.012,0.]]*2),chord=np.array([[-.09,0.]]*2),radii=d.r,
               forces=np.tile([0.,-.15,-1.],(len(d.r),1)),inputs_sha256={},pose="synthetic")
    material = json.loads(Path("examples/rotating-isotropic.json").read_bytes())
    return ref,material


class CoupledTests(unittest.TestCase):
    def test_undeformed_disk_matches_both_hands(self):
        ref,_ = trial()
        for sign in (1,-1):
            d = Disk(replace(ref["case"],rotation=sign))
            p = np.column_stack((d.r,np.full_like(d.r,.014),np.zeros_like(d.r)))
            axial = d.r*2
            swirl = .5*d.r*sign
            load = d.loads(axial,sign*swirl)
            row,air = forces(d,axial,swirl,p,np.tile(np.eye(3),(len(d.r),1,1)),p)
            np.testing.assert_allclose(row["dT_N"],load["dT_N"])
            np.testing.assert_allclose(row["dQ_Nm"],sign*load["dQ_Nm"])
            np.testing.assert_allclose(np.cross(p,air)[:,2],-row["dQ_Nm"]/d.case.blade_count)
            np.testing.assert_allclose(air[:,2],-row["dT_N"]/d.case.blade_count)

    def test_moved_quarter_chord_uses_current_torque_arm(self):
        ref,_ = trial()
        d = Disk(ref["case"])
        rest = np.column_stack((d.r,np.zeros((len(d.r),2))))
        points = rest + [.01,.02,-.01]
        a = .04
        frames = np.tile([[np.cos(a),-np.sin(a),0.],[np.sin(a),np.cos(a),0.],[0.,0.,1.]],(len(d.r),1,1))
        row,f = forces(d,d.r*2,d.r*.5,points,frames,rest)
        np.testing.assert_allclose(row["dQ_Nm"],-d.case.blade_count*np.cross(points,f)[:,2])
        self.assertGreater(abs(np.cross(points-rest,f)[:,2]).sum(),1.e-5)
        with self.assertRaisesRegex(ValueError,"Reversed"):
            forces(d,d.r*2,d.r*1000.,points,frames,rest)

    def test_shared_convergence_and_flags(self):
        ref,material = trial()
        doc = analyze(ref,material,16)
        self.assertTrue(doc["flow"]["converged"])
        self.assertLess(doc["shaft_error_fraction"],1.e-4)
        self.assertEqual(doc["status"],"review")
        self.assertGreater(doc["structure"]["peak_over_span"],0.)
        for r in doc["history"][-3:]:
            self.assertLessEqual(r["twist_residual_deg"],1.e-4)
            self.assertLess(r["load_change"],.001)
            self.assertLess(r["field_change"],.003)
        self.assertNotAlmostEqual(doc["flow"]["thrust_N"],Run(ref["case"]).solve()["summary"]["thrust_N"],places=3)

    def test_nearly_rigid_limit(self):
        ref,mat = trial()
        rigid = Run(ref["case"]).solve()
        result = analyze(ref,dict(mat,E_pa=7.e17,G_pa=2.7e17),12)
        self.assertAlmostEqual(result["flow"]["thrust_N"]/rigid["summary"]["thrust_N"],1.,places=6)
        self.assertAlmostEqual(result["flow"]["torque_Nm"]/rigid["summary"]["torque_Nm"],1.,places=6)

    def test_invalid_iteration_and_grid(self):
        ref,mat = trial()
        with self.assertRaisesRegex(ValueError,"grid"):
            CoupledRun(dict(ref,radii=ref["radii"]+.01),mat,16)
        with self.assertRaisesRegex(ValueError,"Relaxation"):
            CoupledRun(ref,mat,16,relaxation=0.)
        with self.assertRaisesRegex(ValueError,"failed to converge"):
            analyze(dict(ref,case=replace(ref["case"],max_steps=1)),mat,16)
