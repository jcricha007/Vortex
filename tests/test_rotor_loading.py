from types import SimpleNamespace
import unittest

import numpy as np

from vortex.rotor_loading import frame, reduce_loads, root_table
from vortex.rotor_transfer import transfer


def pair(sign=1):
    rotor = SimpleNamespace(rotation=sign,omega=4.,phase_deg=0.,blade_count=2,
                            radius_m=1.,sections=[(.1,.08,0.)])
    audits = []
    for i,y in enumerate((.5,-.5),1):
        center = [0.,y,0.]
        def component(f):
            return dict(force_N=f,moment_Nm=np.cross(center,f).tolist())
        def report(f):
            return dict(applied_force_N=f,applied_moment_Nm=np.cross(center,f).tolist())
        components = dict(centrifugal=component([0.,16*y,0.]),
                          spin_acceleration=component([2*sign*y,0.,0.]),
                          gravity_and_hub_acceleration=component([1.,0.,-10.]))
        body = dict(shaft_origin_m=[0.,0.,0.],omega_rad_s=sign*4.,angular_accel_z_rad_s2=sign*2.,
                    gravity_m_s2=[0.,0.,-9.],hub_acceleration_m_s2=[-1.,0.,1.],centroid_m=center,
                    mass_kg=1.,density_kg_m3=6.,polar_inertia_kg_m2=.25,components=components)
        audits.append(dict(blade=i,body=body,aerodynamic_balance=report([2*sign*y,0.,5.]),
                           balance=report([4*sign*y+1.,16*y,-5.])))
    return rotor,dict(thrust_N=10.,torque_Nm=float(sign)),audits


class RotorLoadingTests(unittest.TestCase):
    def test_root_shift_translation_and_spin_reversal(self):
        for sign in (1,-1):
            result = reduce_loads(*pair(sign))
            np.testing.assert_allclose(result["applied"],[2,0,-10,0,0,-2*sign])
            self.assertEqual(len(root_table(result)),10)
            for i,r in enumerate(result["roots"]):
                self.assertAlmostEqual(r["centrifugal_radial_N_per_kg"],8.)
                self.assertAlmostEqual(r["combined"]["radial_N"],8.)
                self.assertAlmostEqual(r["combined"]["axial_N"],-5.)
                self.assertAlmostEqual(r["combined"]["flap_Nm"],2.)
                self.assertAlmostEqual(r["combined"]["edge_Nm"],-.4*(2*sign+(-1)**i))
                self.assertAlmostEqual(r["components"]["aerodynamic"]["flap_Nm"],-2.)

    def test_rotated_frame_and_signs(self):
        rotor,_,_ = pair()
        rotor.phase_deg = 90.
        np.testing.assert_allclose(frame(rotor,1),np.diag([-1.,-1.,1.]),atol=1.e-15)

    def test_reject_stale_or_duplicate_loads(self):
        for kind in ("spin","balance","motion","missing","torque"):
            rotor,point,audits = pair()
            if kind=="spin":
                audits[0]["body"]["components"]["spin_acceleration"]["moment_Nm"][2] *= -1
            elif kind=="balance":
                audits[1]["balance"]["applied_force_N"][1] *= 2
            elif kind=="motion":
                audits[0]["body"]["omega_rad_s"] *= -1
            elif kind=="missing":
                audits[0]["blade"] = 2
            else:
                point["torque_Nm"] *= -1
            with self.assertRaises(ValueError,msg=kind):
                reduce_loads(rotor,point,audits)

    def test_body_acceleration_requires_unique_mass_basis(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as temp:
            for kwargs in (dict(gravity=[0.,0.,-9.]),dict(angular_accel=1.),
                           dict(body_density=6.,blade_mass_kg=2.)):
                with self.assertRaisesRegex(ValueError,"mass"):
                    transfer(None,None,[],Path(temp)/"out",young_pa=1.,poisson=.3,max_distance=.02,**kwargs)
