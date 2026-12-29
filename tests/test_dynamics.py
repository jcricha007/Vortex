import importlib.util
import unittest

import numpy as np

from vortex.dynamics import campbell,crossings,jacobians,matrices,modes
from test_spin import straight


@unittest.skipUnless(importlib.util.find_spec("scipy"),"optional SciPy")
class ModalTests(unittest.TestCase):
    def test_cantilever_and_orders(self):
        b = straight(48)
        rows,hits = campbell(b,[0,30,60,90],count=2,retained=6,orders=[1,2])
        for k in (0,1):
            expected = 1.87510407**2*np.sqrt(k+2)/(2*np.pi)
            self.assertAlmostEqual(rows[k]["frequency_Hz"],expected,delta=.001)
        self.assertGreater(rows[-2]["frequency_Hz"],rows[0]["frequency_Hz"])
        self.assertTrue(hits)
        self.assertTrue(all(a["lo_rpm"]<=a["rpm"]<=a["hi_rpm"] for a in hits))
        with self.assertRaises(ValueError):
            campbell(b,[0,1,1])

    def test_velocity_jacobian(self):
        rng = np.random.default_rng(22)
        b = straight(6)
        b.second[:] = .0002*np.eye(2)
        b.__post_init__()
        b.free[1,0] = False
        v = rng.normal(size=b.free.shape)*b.free
        s = b.solve(rng.normal(size=b.center.shape),10)
        p,J = jacobians(b,s)
        ends = [jacobians(b,{**b.state(s["q"]+d*v,np.zeros_like(p[:,0]),0),
                            "q":s["q"]+d*v})[0] for d in (-1.e-6,1.e-6)]
        np.testing.assert_allclose(J@v[b.free],(ends[1]-ends[0])/2.e-6,atol=1.e-8)
        a = matrices(b,s)
        np.testing.assert_allclose(a["G"],-a["G"].T)
        self.assertGreater(np.linalg.norm(a["G"]),0.)
        f,g = [modes(a,w,6)[0] for w in (10,-10)]
        np.testing.assert_allclose(f,g)

    def test_grid_hit_once(self):
        rows = [dict(mode=1,rpm=r,frequency_Hz=1.,assurance=1.) for r in (0,60,120)]
        hits = crossings(rows,[1])
        self.assertEqual(len(hits),1)
        self.assertEqual(hits[0]["rpm"],60.)
