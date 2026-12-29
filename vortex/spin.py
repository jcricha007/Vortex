"""Finite rotations of a discretized elastic blade in a steady rotating frame."""
from dataclasses import dataclass
import math

import numpy as np


def skew(x):
    a,b,c = np.asarray(x).T
    z = np.zeros_like(a)
    return np.stack((z,-c,b,c,z,-a,-b,a,z),axis=1).reshape(-1,3,3)


def mv(a,x):
    return (a@x[...,None])[...,0]


def cumulative(x):
    return np.cumsum(x[::-1],axis=0)[::-1]


def rotations(q):
    """Intrinsic XYZ increments. Each column is an instantaneous world rotation axis."""
    a,b,c = np.cos(q).T
    i,j,k = np.sin(q).T
    z = np.zeros(len(q))
    o = np.ones(len(q))
    local = np.stack((b*c,-b*k,j,a*k+i*j*c,a*c-i*j*k,-i*b,
                      i*k-a*j*c,i*c+a*j*k,a*b),axis=1).reshape(-1,3,3)
    axes = np.stack((o,z,j,z,a,-i*b,z,i,a*b),axis=1).reshape(-1,3,3)
    frames = np.empty((len(q)+1,3,3))
    frames[0] = np.eye(3)
    for index,m in enumerate(local):
        frames[index+1] = frames[index]@m
    return frames,frames[:-1]@axes


@dataclass
class Blade:
    """SI nodal centers, pressure points, masses, transverse mass moments and joint stiffness."""
    center: np.ndarray
    pressure: np.ndarray
    mass: np.ndarray
    second: np.ndarray
    stiffness: np.ndarray
    pivot: np.ndarray

    def __post_init__(self):
        n = len(self.center)
        for value,shape in ((self.center,(n,3)),(self.pressure,(n,3)),(self.mass,(n,)),
                            (self.second,(n,2,2)),(self.stiffness,(n-1,3,3)),(self.pivot,(n-1,3))):
            if np.shape(value)!=shape or not np.isfinite(value).all():
                raise ValueError("Inconsistent blade discretization")
        if (not 2<=n<=601 or np.min(self.mass)<0 or np.sum(self.mass)<=0 or
                np.min(np.linalg.eigvalsh(self.second)) < -1.e-14 or
                not np.allclose(self.stiffness,self.stiffness.transpose(0,2,1)) or
                np.min(np.linalg.eigvalsh(self.stiffness))<=0):
            raise ValueError("Check mass, section stiffness and element count")
        # Four satellite masses reproduce each section's mass and second moment.
        w,v = np.linalg.eigh(self.second)
        scales = np.sqrt(2*np.maximum(w,0)/np.where(self.mass>0,self.mass,1)[:,None])
        pair = (v*scales[:,None,:]).transpose(0,2,1)
        self.offset = np.zeros((n,5,3))
        self.offset[:,:4,1:] = np.concatenate((pair,-pair),axis=1)
        self.offset[:,4] = self.pressure-self.center
        self.weights = np.outer(self.mass,[.25,.25,.25,.25,0.])
        self.first = 0
        self.free = np.ones_like(self.pivot,dtype=bool)

    def state(self,q,loads,omega2,tangent=True):
        """Potential, exact generalized residual and consistent tangent at fixed speed."""
        frame,axis = rotations(q)
        arm = mv(frame[:-1],self.pivot-self.center[:-1])
        step = arm+mv(frame[1:],self.center[1:]-self.pivot)
        center = self.center[0]+np.vstack((np.zeros(3),np.cumsum(step,axis=0)))
        joints = center[:-1]+arm
        x = center[:,None,:]+self.offset@frame.transpose(0,2,1)
        initial = self.center[:,None,:]+self.offset
        force = x*(self.weights*omega2)[:,:,None]*[1.,1.,0.]
        spin_work = .5*omega2*np.sum(self.weights[:,:,None]*(x-initial)[:,:,:2]*(x+initial)[:,:,:2])
        force[:,4] = loads
        restoring = mv(self.stiffness,q)
        elastic = .5*np.sum(q*restoring)
        potential = elastic-spin_work-np.sum(loads*(x[:,4]-self.pressure))
        # Every outboard load follows an upstream virtual rotation about that joint.
        # Wrench is about the shaft. S maps instantaneous joint rates to rigid twists.
        f = force.sum(axis=1)
        moment = np.cross(x,force).sum(axis=1)
        wrench = cumulative(np.column_stack((f,moment)))
        S = np.concatenate((skew(joints)@axis,axis),axis=1)
        residual = restoring-mv(S.transpose(0,2,1),wrench[1:])
        out = dict(center=center,frames=frame,joints=joints,points=x[:,4],loads=f,wrench=wrench,
                   energy=elastic,potential=potential,residual=residual)
        if not tangent:
            return out
        # Derivative of the outboard wrench with respect to a spatial twist.
        # Each point has dx = dv + dw cross x and dF = m omega² P_xy dx.
        # The second term in dM is dx cross F, including the dead strip loads.
        px = skew(x.reshape(-1,3))
        pf = skew(force.reshape(-1,3))
        D = np.concatenate((np.broadcast_to(np.eye(3),px.shape),-px),axis=2)
        df = (omega2*self.weights.ravel())[:,None,None]*D*np.array([1.,1.,0.])[None,:,None]
        derivative = np.concatenate((df,px@df-pf@D),axis=1).reshape(len(f),5,6,6).sum(axis=1)
        right = cumulative(derivative)[1:]@S
        # For j <= k, axis j is independent of coordinate k. Fill by symmetry.
        upper = -S.transpose(0,2,1).reshape(-1,6)@right.transpose(0,2,1).reshape(-1,6).T
        n = np.arange(len(q))*3
        upper[n[:,None,None]+np.arange(3)[:,None],n[:,None,None]+np.arange(3)] += self.stiffness
        out["tangent"] = np.triu(upper)+np.triu(upper,1).T
        return out

    def solve(self,loads,omega,*,start=None,steps=4,tolerance=1.e-9,max_iterations=30):
        """Load continuation in aerodynamic force and omega squared, with backtracking."""
        loads = np.asarray(loads,float)
        if (loads.shape!=self.center.shape or not np.isfinite(loads).all() or not math.isfinite(omega)
                or type(steps)!=int or not 1<=steps<=100 or not 0<tolerance<=1.e-5
                or type(max_iterations)!=int or not 1<=max_iterations<=100):
            raise ValueError("Invalid loads, speed or iteration settings")
        q = np.zeros_like(self.pivot) if start is None else np.array(start,float,copy=True)
        if q.shape!=self.pivot.shape or not np.isfinite(q).all() or np.max(abs(q))>.5:
            raise ValueError("Invalid starting rotations")
        history = []
        free = self.free.ravel()
        if not free.any() or np.any(q[~self.free]):
            raise ValueError("Invalid restrained joint coordinates")
        for fraction in np.linspace(1/steps,1.,steps):
            f,w = loads*fraction,omega**2*fraction
            for it in range(max_iterations+1):
                state = self.state(q,f,w)
                g = state["residual"].ravel()[free]
                error = float(max(abs(g)))
                K = state["tangent"][np.ix_(free,free)]
                if not np.isfinite(K).all() or not np.isfinite(error):
                    raise ValueError("Nonfinite rotating equilibrium")
                try:
                    np.linalg.cholesky(K)
                except np.linalg.LinAlgError as exc:
                    raise ValueError("Unstable tangent. Refine continuation or review restraint") from exc
                if error<=tolerance:
                    history.append(dict(fraction=float(fraction),iterations=it,residual_Nm=error))
                    break
                if it==max_iterations:
                    raise ValueError("Rotating equilibrium did not converge")
                dq = np.zeros_like(q)
                dq[self.free] = np.linalg.solve(K,-g)
                for scale in .5**np.arange(16):
                    trial = q+scale*dq
                    if np.max(abs(trial))>.5:
                        continue
                    candidate = self.state(trial,f,w,False)
                    if (candidate["potential"]<=state["potential"]+.0001*scale*(g@dq[self.free])
                            or np.linalg.norm(candidate["residual"][self.free])<.5*np.linalg.norm(g)):
                        q = trial
                        break
                else:
                    raise ValueError("Refine the blade mesh or reduce the load increment")
        state.update(q=q,history=history,omega_rad_s=float(omega))
        return state
