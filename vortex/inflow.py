"""Uniform dynamic inflow in physical units for an isolated axial rotor."""
import math

import numpy as np

from .case import number
from .disk import Disk


MASS = 128/(75*math.pi)


def rate(radius,thrust,density,axial,induced):
    """Pitt-Peters uniform apparent mass, axial airspeed positive downstream."""
    return (thrust/(density*math.pi*radius**2)-2*induced*(axial+induced))/(MASS*radius)


class Axial:
    """Instantaneous blade elements and a single induced velocity state."""

    def __init__(self,case):
        if len(case.stages())!=1:
            raise ValueError("Dynamic inflow requires one rotor")
        self.disk = Disk(case)
        self.case = case

    def flow(self,v):
        d,c = self.disk,self.case
        loads = d.loads(v+c.axial_m_s,0.)
        thrust = float(loads["dT_N"].sum())
        torque = float(loads["dQ_Nm"].sum())
        conf = loads["polar_confidence"]
        if not all(map(math.isfinite,(thrust,torque,v))) or v<0:
            raise ValueError("Invalid inflow state. Reduce the time step or check powered operation")
        return dict(induced_m_s=float(v),thrust_N=thrust,torque_Nm=c.rotation*torque,
                    power_W=c.omega*torque,
                    rate_m_s2=rate(c.radius_m,thrust,c.density_kg_m3,c.axial_m_s,v),
                    limited=bool(loads["polar_limited"].any()),
                    uncertain=bool(np.any((conf>=0)&(conf<.8))))

    def equilibrium(self):
        lo,hi = 0.,self.case.tip_speed
        if self.flow(lo)["rate_m_s2"]<=0 or self.flow(hi)["rate_m_s2"]>=0:
            raise ValueError("No powered axial equilibrium")
        for _ in range(48):
            vi = (lo+hi)/2
            if self.flow(vi)["rate_m_s2"]>0:
                lo = vi
            else:
                hi = vi
        state = self.flow(vi)
        if state["power_W"]<=0 or abs(state["rate_m_s2"])>1e-6:
            raise ValueError("Unsettled axial equilibrium")
        return state

    def advance(self,v,dt):
        """One fourth-order step with the rotor command held over the interval."""
        if number(dt,"Time step")<=0 or number(v,"Induction")<0:
            raise ValueError("Positive step and nonnegative induced velocity required")
        a = self.flow(v)
        b = self.flow(v+.5*dt*a["rate_m_s2"])
        c = self.flow(v+.5*dt*b["rate_m_s2"])
        d = self.flow(v+dt*c["rate_m_s2"])
        def mean(k):
            return (a[k]+2*b[k]+2*c[k]+d[k])/6
        result = self.flow(v+dt*mean("rate_m_s2"))
        for flag in ("limited","uncertain"):
            result[flag] = any(x[flag] for x in (a,b,c,d,result))
        result["energy_J"] = dt*mean("power_W")
        result["impulse_Ns"] = dt*mean("thrust_N")
        return result
