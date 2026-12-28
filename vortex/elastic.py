"""Steady shaft-axis flow with per-strip pitching loads and elastic torsion."""
import numpy as np

from .case import number
from .solver import Run


def validate(spec):
    keys = {"axis_xc","reference_chord_m","reference_GJ_Nm2","max_twist_deg"}
    if not isinstance(spec,dict) or set(spec)!=keys:
        raise ValueError("Specify elastic axis, reference chord, torsional rigidity and twist limit")
    for k in keys:
        number(spec[k],k)
    if (not 0<=spec["axis_xc"]<=1 or not 0<spec["max_twist_deg"]<=10
            or min(spec["reference_chord_m"],spec["reference_GJ_Nm2"])<=0):
        raise ValueError("Check positive torsion data, axis within chord and twist limit through 10 degrees")


def compliance(disk,spec):
    """Torque to twist at strip centers, fixed at the active blade root."""
    validate(spec)
    case = disk.case
    r,chord,_ = np.asarray(case.sections).T
    root = case.root*case.radius_m
    x = np.unique(np.r_[root,disk.r,r[r>case.root]*case.radius_m])
    c = np.interp(x/case.radius_m,r,chord)/spec["reference_chord_m"]
    # Exact integral of 1/GJ for piecewise linear c and GJ proportional to c^4.
    a,b = c[:-1],c[1:]
    delta = np.diff(x)*(a*a+a*b+b*b)/(3*a**3*b**3*spec["reference_GJ_Nm2"])
    flexibility = np.interp(disk.r,x,np.r_[0,np.cumsum(delta)])
    return np.minimum.outer(flexibility,flexibility)


class ElasticRun(Run):
    """Relax static twist during pseudo-time steps and require moment closure."""

    def __init__(self,case,spec):
        if len(case.stages())!=1 or case.wake_enabled:
            raise ValueError("Elastic trim requires a single steady disk")
        super().__init__(case)
        self.spec = spec
        self.flex = compliance(self.disk,spec)
        self.rigid = self.disk.pitch.copy()
        self.offset = np.zeros_like(self.rigid)
        self.correction = np.zeros_like(self.rigid)

    def sample(self,index=0):
        self.offset += .25*self.correction
        self.disk.pitch = self.rigid+self.offset
        loads = super().sample(index)
        d,c = self.disk,self.case
        # Project the force on one blade onto its section normal.
        normal = (loads["dT_N"]*np.cos(d.pitch)+
                  c.rotation*loads["dQ_Nm"]/d.r*np.sin(d.pitch))/c.blade_count
        self.moment = (self.spec["axis_xc"]-.25)*d.chord*normal
        self.correction = self.flex@self.moment-self.offset
        if not np.isfinite(self.correction).all() or np.max(abs(self.offset))>np.deg2rad(12):
            raise ValueError("Torsion diverged or exceeded the small-angle model")
        return loads

    def checkpoint(self,loads):
        row = super().checkpoint(loads)
        row["twist_residual_deg"] = float(np.rad2deg(abs(self.correction).max()))
        row["tip_twist_deg"] = float(np.rad2deg(self.offset[-1]))
        return row

    def result(self,loads):
        result = super().result(loads)
        residual = self.history[-1]["twist_residual_deg"]
        if residual>1.e-4 or np.any(self.disk.pitch<0) or np.any(self.disk.pitch>np.pi/3):
            raise ValueError("Twist failed to settle within 0.0001 degree or pitch left 0–60 degrees")
        shift = np.rad2deg(self.offset)
        result["elastic"] = dict(spec=self.spec,twist_residual_deg=residual,
            tip_twist_deg=float(shift[-1]),peak_twist_deg=float(abs(shift).max()),
            twist_deg=shift.tolist(),r_over_R=(self.disk.r/self.case.radius_m).tolist(),
            root_pitch_moment_Nm=float(self.moment.sum()))
        result["warnings"].append("Static twist feedback. Bending and the rigid reference solution are separate.")
        return result
