"""Steady sectional feedback between the Vortex disk and a rotating elastic blade."""
import argparse
import math
from pathlib import Path
import json

import numpy as np

from .case import number
from . import grip as support
from .rotating import discretize,interpolate,project,read_grip,reference,save,summary
from .solver import Run


def strip_pose(blade,state,radii):
    """Interpolated pressure centers and proper orthogonal section directors."""
    i = blade.first
    x = blade.center[i:,0]
    points = interpolate(x,state["points"][i:],radii)
    frames = interpolate(x,state["frames"][i:],radii)
    a,s,b = np.linalg.svd(frames)
    frames = a@b
    if min(s.ravel())<.5 or min(np.linalg.det(frames))<=0:
        raise ValueError("Unresolved section rotation")
    return points,frames


def forces(disk,axial,swirl,pressure,frames,initial):
    """Resolve relative velocity and air reaction in the current section axes."""
    c = disk.case
    y,z = frames[:,:,1],frames[:,:,2]
    # Retain the rigid Vortex disk velocity convention. Add the change of
    # blade velocity at each quarter chord in the rotating frame.
    dx,dy,_ = (pressure-initial).T
    spin = c.rotation*c.omega
    velocity = np.column_stack((spin*dy,swirl-spin*(disk.r+dx),axial))
    tangential = -c.rotation*np.sum(velocity*y,axis=1)
    local_axial = np.sum(velocity*z,axis=1)
    if np.min(tangential)<=0:
        raise ValueError("Reversed relative tangential velocity")
    row = disk.loads(local_axial,c.omega*disk.r-tangential)
    fluid = z*row["dT_N"][:,None]+y*(c.rotation*row["dQ_Nm"]/disk.r)[:,None]
    row["dT_N"] = fluid[:,2]
    row["dQ_Nm"] = np.cross(pressure,fluid)[:,2]
    row["dT_dr_N_m"] = row["dT_N"]/disk.dr
    row["swirl_m_s"] = swirl
    return row,-fluid/c.blade_count


class CoupledRun(Run):
    def __init__(self,ref,material,divisions,grip=None,relaxation=.55):
        c = ref["case"]
        if len(c.stages())!=1 or c.wake_enabled:
            raise ValueError("Coupling requires an isolated steady rotor")
        super().__init__(c)
        if (ref["radii"].shape!=self.disk.r.shape or
                not np.allclose(ref["radii"],self.disk.r,atol=1.e-12,rtol=1.e-11)):
            raise ValueError("Aeroelastic strip grid differs from the source run")
        self.factor = number(relaxation,"relaxation")
        if not 0<self.factor<=1:
            raise ValueError("Relaxation must be in (0,1]")
        self.ref,self.grip = ref,grip
        self.blade,self.chord = discretize(ref,material,divisions,grip)
        b = self.blade
        self.initial = interpolate(b.center[b.first:,0],b.pressure[b.first:],self.disk.r)
        self.points = self.initial.copy()
        self.directors = np.tile(np.eye(3),(len(self.disk.r),1,1))
        self.q = np.zeros_like(b.pivot)
        self.last = None

    def sample(self,index=0):
        i = self.disk.active
        j = self.grid.shape[0]
        axial = self.u[i,j]
        swirl = self.angular[i,j-1:j+1].mean(axis=1)/self.grid.r[i,0]
        row,self.air = forces(self.disk,axial,swirl,self.points,self.directors,self.initial)
        return row

    def checkpoint(self,loads):
        row = super().checkpoint(loads)
        # Wait for the initial wake to develop before the first structural update.
        if self.travel<1.:
            row.update(twist_residual_deg=None,orientation_residual_deg=None,
                       position_residual_R=None,structural_residual_Nm=None)
            return row
        c,b = self.case,self.blade
        nodal = project(b,self.disk.r,self.air)
        state = b.solve(nodal,c.omega,start=self.last["q"] if self.last else None,
                        steps=1 if self.last else 4)
        target,frames = strip_pose(b,state,self.disk.r)
        position = float(np.max(np.linalg.norm(target-self.points,axis=1))/c.radius_m)
        # Frobenius distance of two rotation matrices is 2 sqrt(2) sin(theta/2).
        d = np.max(np.linalg.norm(frames-self.directors,axis=(1,2)))
        angle = float(np.degrees(2*np.arcsin(min(1.,d/np.sqrt(8.)))))
        if self.grip and support.response(b,state,self.grip)["stop_margin_deg"]<=0:
            raise ValueError("Grip stop encountered during aeroelastic iteration")
        row.update(twist_residual_deg=max(angle,math.degrees(position)),orientation_residual_deg=angle,
                   position_residual_R=position,structural_residual_Nm=state["history"][-1]["residual_Nm"])
        self.last = state
        # Save the actual strip pose at which this checkpoint's loads were evaluated.
        self.used_points = self.points
        self.used_air = self.air
        self.q += self.factor*(state["q"]-self.q)
        relaxed = b.state(self.q,nodal,c.omega**2,False)
        self.points,self.directors = strip_pose(b,relaxed,self.disk.r)
        return row


def analyze(ref,material,divisions=64,grip=None,relaxation=.55):
    run = CoupledRun(ref,material,divisions,grip,relaxation)
    flow = run.solve()
    if not run.converged or run.last is None:
        raise ValueError("Coupled flow and structural motion failed to converge")
    c = run.case
    aero = flow["summary"]
    rings = flow["rings"]
    response = summary(run.blade,run.chord,run.last,c.rotation)
    if grip:
        response["grip"] = support.response(run.blade,run.last,grip)
    # Verify the force and shaft torque actually sent to the fluid, then
    # compare them to the equilibrium on the newly solved structure.
    t = -c.blade_count*run.used_air[:,2].sum()
    q = -c.blade_count*np.cross(run.used_points,run.used_air)[:,2].sum()
    actual = np.array([aero["thrust_N"],aero["torque_Nm"]])
    if not np.allclose([t,q],actual,rtol=1.e-10,atol=1.e-10):
        raise ValueError("Air and blade loads disagree")
    recovered = -c.blade_count*run.last["wrench"][0,[2,5]]
    mismatch = float(np.max(abs(recovered-actual)/np.maximum(1.e-9,abs(actual))))
    base = project(run.blade,ref["radii"],ref["forces"])
    fixed = run.blade.solve(base,c.omega)
    control = summary(run.blade,run.chord,fixed,c.rotation)
    rigid_t = float(-c.blade_count*ref["forces"][:,2].sum())
    rigid_q = float(-c.blade_count*np.dot(ref["radii"],ref["forces"][:,1]))
    holds = []
    if mismatch>1.e-4:
        holds.append("Shaft reaction mismatch")
    if min(t,c.rotation*q)<=0 or min(rings["axial_m_s"])<0:
        holds.append("Reversed or nonpropulsive flow")
    if any(rings["polar_limited"]) or min(rings["polar_confidence"])<.8:
        holds.append("Clipped, unknown or low-confidence polar")
    if max(c.tip_mach,max(rings["mach"]))>.3:
        holds.append("Mach outside incompressible screen")
    if response["peak_over_span"]>.1 or response["max_pitch_change_deg"]>10:
        holds.append("Large movement on the fixed disk")
    strips = [dict(radius_m=float(r),x_m=float(x),y_m=float(y),z_m=float(z),Fx_N=float(fx),Fy_N=float(fy),
                   Fz_N=float(fz),Re=rings["Re"][i],alpha_deg=rings["alpha_deg"][i],
                   confidence=rings["polar_confidence"][i],limited=rings["polar_limited"][i])
              for i,(r,(x,y,z),(fx,fy,fz)) in enumerate(zip(run.disk.r,run.used_points,run.used_air))]
    return dict(schema="vortex.coupled/1",inputs_sha256=ref["inputs_sha256"],pose=ref["pose"],
                status="review" if holds else "screen",reasons=holds,relaxation=relaxation,
                material=material,divisions=divisions,hardware=grip[0] if grip else None,
                support=grip[1] if grip else None,blade_count=c.blade_count,rotation=c.rotation,
                rigid_thrust_N=rigid_t,rigid_torque_Nm=rigid_q,fixed=control,structure=response,flow=aero,
                recovered_shaft=recovered.tolist(),shaft_error_fraction=mismatch,
                history=run.history,strips=strips,warnings=flow["warnings"],
                scope="Steady two-way sectional feedback. Original flow annuli and disk plane. "
                      "The fluid receives thrust and signed torque only. No radial forcing, wake motion or certification.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","material"):
        p.add_argument(name,type=Path)
    p.add_argument("--grip",type=Path)
    p.add_argument("--katana-root",type=Path)
    p.add_argument("--divisions",type=int,default=64)
    p.add_argument("--relaxation",type=float,default=.55)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    try:
        ref = reference(a.run,a.katana)
        grip = read_grip(a.katana,ref,a.grip,a.katana_root)
        doc = analyze(ref,json.loads(a.material.read_bytes()),a.divisions,grip,a.relaxation)
        save(a.out,doc,dict(checkpoints=doc["history"],strips=doc["strips"],stations=doc["structure"]["stations"]))
        print(doc["status"],doc["flow"]["thrust_N"],doc["flow"]["torque_Nm"],doc["reasons"])
    except (OSError,ImportError,KeyError,TypeError,ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
