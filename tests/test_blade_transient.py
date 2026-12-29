from dataclasses import replace
import importlib.util
import unittest

import numpy as np

from test_coupled import trial
from vortex.blade_transient import Reduced,schedule,step


def command(t,r):
    return dict(time_rev=t,speed_fraction=r,collective_delta_deg=0,cos_deg=0,
                sin_deg=0,inflow_delta_m_s=0,hub_axial_m_s2=0)


class TransientTests(unittest.TestCase):
    def test_exact_rotation_command(self):
        ref,_ = trial()
        c = replace(ref["case"],rotation=-1,phase_deg=30)
        t,u,alpha,psi = schedule([command(0,0),command(2,1),command(3,1),command(5,0)],c,64)
        self.assertAlmostEqual(t[-1],5*60/c.rpm)
        self.assertAlmostEqual(psi[-1]-psi[0],-6*np.pi)
        self.assertLess(alpha[64],0.)
        self.assertGreater(alpha[-65],0.)
        self.assertEqual(u[-1,0],0.)
        with self.assertRaises(ValueError):
            schedule([command(0,1),command(1,0)],c,64)

    def test_free_vibration_energy_and_order(self):
        errors = []
        for n in (16,32):
            q,v,a = np.array([[1.],[0.],[-4.]])
            for _ in range(n):
                q,v,a,_,_,_ = step(q,v,a,1/n,np.array([[4.]]),np.zeros((1,1)),
                                   np.zeros(1),lambda q,v:(np.zeros(1),))
            self.assertAlmostEqual(float(v@v+4*q@q),4.,places=10)
            errors.append(abs(q[0]-np.cos(2.)))
        self.assertGreater(errors[0]/errors[1],3.9)

    @unittest.skipUnless(importlib.util.find_spec("scipy"),"optional SciPy")
    def test_air_and_inertial_loads(self):
        ref,mat = trial()
        for sign in (-1,1):
            c = replace(ref["case"],rotation=sign)
            model = Reduced({**ref,"case":c},mat,None,12,3,.02)
            d = model.disk
            z = np.zeros(3)
            wake = np.column_stack([d.r*2,d.r*.5*sign])
            forces = model.air(z,z,1.,0,0,wake)[1]
            rigid = d.loads(wake[:,0],sign*wake[:,1])
            np.testing.assert_allclose(forces[:,2],-rigid["dT_N"]/c.blade_count)
            np.testing.assert_allclose(forces[:,1],-sign*rigid["dQ_Nm"]/c.blade_count/d.r)
            still = model.air(z,z,0.,0,0,wake)[1]
            np.testing.assert_array_equal(still,0.)
            f,_ = model.reaction(z,z,z,0.,0.,3.,still)
            np.testing.assert_allclose(f,[0,0,-3*model.m.sum()])
            f,_ = model.reaction(z,z,z,0.,2.,0.,still)
            self.assertAlmostEqual(f[1],-2*(model.m@model.x[:,0]))
