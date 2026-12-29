import unittest
import numpy as np

from vortex.spin import Blade
from vortex.rotating import discretize, pitch_change, project


def straight(n=20):
    x = np.zeros((n+1,3))
    x[:,0] = np.linspace(0,1,n+1)
    mass = np.ones(n+1)/n
    mass[[0,-1]] *= .5
    return Blade(x,x.copy(),mass,np.zeros((n+1,2,2)),
                 np.tile(np.diag([1.,2.,3.])*n,(n,1,1)),(x[1:]+x[:-1])*.5)


class SpinTests(unittest.TestCase):
    def test_full_tangent_and_first_variation(self):
        rng = np.random.default_rng(17)
        blade = straight(6)
        blade.center[:,1:] += rng.normal(0,.02,(7,2))
        blade.second[:] = np.eye(2)*.001
        blade.__post_init__()
        loads = rng.normal(size=(7,3))
        q = rng.normal(0,.1,(6,3))
        a = blade.state(q,loads,72.)
        for dq in rng.normal(size=(4,6,3)):
            h = 1.e-6
            l,r = [blade.state(q+s*h*dq,loads,72.) for s in (-1,1)]
            self.assertAlmostEqual((r["potential"]-l["potential"])/(2*h),
                                   np.sum(a["residual"]*dq),delta=1.e-7)
            np.testing.assert_allclose(a["tangent"]@dq.ravel(),
                (r["residual"]-l["residual"]).ravel()/(2*h),rtol=1.e-7,atol=1.e-7)

    def test_centrifugal_stiffening_and_spin_direction(self):
        blade = straight(40)
        loads = np.zeros_like(blade.center)
        spinning = blade.solve(loads,12.)
        np.testing.assert_allclose(spinning["wrench"][0],[72,0,0,0,0,0])
        loads[-1,2] = 1.
        zero,fast,reverse = [blade.solve(loads,w) for w in (0.,12.,-12.)]
        self.assertGreater(zero["center"][-1,2],fast["center"][-1,2]*5)
        np.testing.assert_allclose(fast["center"],reverse["center"])
        self.assertLess(zero["center"][-1,0],1.)
        self.assertAlmostEqual(fast["wrench"][0,2],1.)

    def test_one_joint_exact_equilibrium(self):
        blade = straight(1)
        f = np.array([[0.,0.,0.],[0.,0.,3.]])
        state = blade.solve(f,5.)
        theta = -state["q"][0,1]
        # Half the mass is on the tip and the arm from pivot to tip is 0.5 m.
        x = .5*(1+np.cos(theta))
        self.assertAlmostEqual(2*theta+25*.5*x*.5*np.sin(theta),1.5*np.cos(theta),places=8)

    def test_small_load_and_strip_projection(self):
        b = straight(64)
        radii = np.array([.11,.795,1.])
        f = np.array([[0.,1.,0.],[0.,0.,4.],[0.,3.,1.]])
        p = project(b,radii,f)
        np.testing.assert_allclose(np.cross(b.center,p).sum(axis=0),[0.,-4.18,3.11])
        loads = np.zeros_like(b.center)
        loads[-1,2] = .001
        result = b.solve(loads,0.)
        self.assertAlmostEqual(result["center"][-1,2]/(.001/6),1.,delta=.0001)
        with self.assertRaises(ValueError):
            project(b,np.array([1.1]),f[:1])

    def test_chord_sign_and_refusals(self):
        b = straight()
        theta = np.radians(4.)
        frames = np.array([[[1.,0,0],[0,np.cos(theta),-np.sin(theta)],[0,np.sin(theta),np.cos(theta)]]])
        self.assertAlmostEqual(pitch_change(frames,np.array([[0.,-1.,0.]]),1)[0],-theta)
        for steps in (0,-1,2.5):
            with self.assertRaises(ValueError):
                b.solve(b.center,5.,steps=steps)
        with self.assertRaisesRegex(ValueError,"converge"):
            b.solve(np.ones_like(b.center)*.1,1.,steps=1,max_iterations=1)
        with self.assertRaises(ValueError):
            discretize({},dict(E_pa=2.,G_pa=1.,density_kg_m3=0.),12)
