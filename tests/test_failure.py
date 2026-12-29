from types import SimpleNamespace
import unittest

import numpy as np

from vortex.failure import indices,local,recover,shear
from vortex.rotating import discretize


class PlyTests(unittest.TestCase):
    limits = dict(Xt_pa=100.,Xc_pa=80.,Yt_pa=15.,Yc_pa=50.,S_pa=30.,interaction=-.5)

    def test_allowable_intercepts(self):
        s = np.array([[100,0,0],[-80,0,0],[0,15,0],[0,-50,0],[0,0,30]])
        r,tw = indices(s,self.limits)
        np.testing.assert_allclose(r.max(axis=1),1.)
        np.testing.assert_allclose(tw,1.)
        for k,v in (("interaction",1),("Xc_pa",-100)):
            with self.assertRaises(ValueError):
                indices(s,{**self.limits,k:v})

    def test_stress_rotation_and_interface_equilibrium(self):
        np.testing.assert_allclose(local(np.array([50.,0.,0.]),45.),[25,25,-25])
        np.testing.assert_allclose(local(np.array([0.,10.,0.]),90.),[10,0,0],atol=1.e-12)
        self.assertAlmostEqual(shear((3.,2.,.25),(2.,2.,.25),.5),0)
        self.assertAlmostEqual(shear((3.,2.,.25),(1.,2.,.25),.5),-8.)

    def test_uniform_tension(self):
        ring = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*.05
        ref = dict(case=SimpleNamespace(omega=0.),span=np.array([0.,1.]),profiles=np.array([ring,ring]),
                   chord=np.ones((2,2)),quarter=np.zeros((2,2)))
        spec = dict(label="uniform",core=dict(E_pa=1.e9,G_pa=.4e9,density_kg_m3=1.),
                    materials={"a":dict(E1_pa=1.e9,E2_pa=1.e9,G12_pa=.4e9,nu12=.25,density_kg_m3=1.)},
                    zones=[dict(end=1.,bands=[dict(inner_scale=.5,plies=[
                        dict(material="a",angle_deg=0.,thickness_m=.01)])])])
        blade,_ = discretize(ref,spec,6)
        f = np.zeros_like(blade.center)
        f[-1,0] = 1.
        plies,bonds = recover(ref,blade,blade.solve(f,0.),spec,
                              dict(label="trial",allowables={"a":self.limits},interface_shear_pa=1.))
        self.assertEqual(len(plies),6)
        self.assertEqual(len(bonds),5)
        self.assertAlmostEqual(plies[0]["sigma1_pa"],100.)
        self.assertAlmostEqual(plies[0]["sigma2_pa"],0.)
        self.assertAlmostEqual(plies[0]["max_stress"],1.)
        self.assertAlmostEqual(bonds[0]["shear_pa"],0.)
