"""Spanwise material zones for a rotating blade with nested, balanced laminate bands."""
import math

import numpy as np

from .case import number


def isotropic(spec):
    if not isinstance(spec,dict) or set(spec)!={"E_pa","G_pa","density_kg_m3"}:
        raise ValueError("Supply E_pa, G_pa and density_kg_m3")
    values = tuple(number(spec[k],k) for k in ("E_pa","G_pa","density_kg_m3"))
    if min(values)<=0 or not 0<values[0]/values[1]<3:
        raise ValueError("Check isotropic elastic constants and density")
    return values


def lamina(props,angle):
    """Plane-stress transformed reduced stiffness, engineering shear."""
    keys = ("E1_pa","E2_pa","G12_pa","nu12","density_kg_m3")
    if not isinstance(props,dict) or set(props)!=set(keys):
        raise ValueError("Incomplete lamina constants")
    e1,e2,g,nu,rho = (number(props[k],k) for k in keys)
    if min(e1,e2,g,rho)<=0 or nu**2*e2>=e1 or not -180<=angle<=180:
        raise ValueError("Check ply density, angle and plane-stress stability")
    m,n = math.cos(math.radians(angle)),math.sin(math.radians(angle))
    # Map global engineering strains into material directions. Energy is invariant.
    T = np.array([[m*m,n*n,m*n],[n*n,m*m,-m*n],[-2*m*n,2*m*n,m*m-n*n]])
    Q = np.linalg.inv([[1/e1,-nu/e1,0.],[-nu/e1,1/e2,0.],[0.,0.,1/g]])
    return T.T@Q@T,rho


def laminate(plies,library):
    if not isinstance(plies,list) or not 1<=len(plies)<=128:
        raise ValueError("Supply 1 to 128 plies per band")
    A = np.zeros((3,3))
    mass = thickness = 0.
    for ply in plies:
        if not isinstance(ply,dict) or set(ply)!={"material","angle_deg","thickness_m"}:
            raise ValueError("Specify ply material, angle and thickness")
        t = number(ply["thickness_m"],"ply thickness")
        if t<=0 or not isinstance(ply["material"],str) or ply["material"] not in library:
            raise ValueError("Unknown ply or nonpositive thickness")
        q,rho = lamina(library[ply["material"]],number(ply["angle_deg"],"angle"))
        A += t*q
        mass += t*rho
        thickness += t
    A /= thickness
    if not np.isfinite(A).all() or max(abs(A[:2,2]))>1.e-9*max(A.diagonal()):
        raise ValueError("Use a balanced band. Extension-shear coupling requires a richer model")
    return A[0,0]-A[0,1]**2/A[1,1],A[2,2],mass/thickness


def zones(spec):
    """Per-area and per-second-moment coefficients for similar nested polygons."""
    if isinstance(spec,dict) and "zones" not in spec:
        e,g,rho = isotropic(spec)
        return [dict(end=1.,E_area_pa=e,E_bending_pa=e,G_torsion_pa=g,
                     density_kg_m3=rho,inertia_density_kg_m3=rho)]
    if (not isinstance(spec,dict) or set(spec)!={"label","core","materials","zones"} or
            not isinstance(spec["label"],str) or not spec["label"].strip() or
            not isinstance(spec["materials"],dict) or not isinstance(spec["zones"],list) or
            not 1<=len(spec["zones"])<=32):
        raise ValueError("Identify a core, material library and 1 to 32 labeled zones")
    core = isotropic(spec["core"])
    start = 0.
    rows = []
    for zone in spec["zones"]:
        if (not isinstance(zone,dict) or set(zone)!={"end","bands"} or
                not isinstance(zone["bands"],list) or len(zone["bands"])>32):
            raise ValueError("Specify a zone end and up to 32 nested bands")
        end = number(zone["end"],"zone end")
        if not start+1.e-6<end<=1:
            raise ValueError("Zone ends must increase from root to tip")
        outer = 1.
        values = np.zeros(5)
        for index,band in enumerate([*zone["bands"],None]):
            if index==len(zone["bands"]):
                e,g,rho = core
                inner = 0.
            else:
                if not isinstance(band,dict) or set(band)!={"inner_scale","plies"}:
                    raise ValueError("Specify band inner scale and plies")
                inner = number(band["inner_scale"],"band scale")
                if not 0<=inner<outer:
                    raise ValueError("Band scales must decrease inward")
                e,g,rho = laminate(band["plies"],spec["materials"])
            area,moment = outer**2-inner**2,outer**4-inner**4
            values += [area*e,moment*e,moment*g,area*rho,moment*rho]
            outer = inner
        if not np.isfinite(values).all() or min(values)<=0:
            raise ValueError("Nonpositive or nonfinite section coefficients")
        ea,ei,gj,m,j = map(float,values)
        rows.append(dict(end=end,E_area_pa=ea,E_bending_pa=ei,G_torsion_pa=gj,
                         density_kg_m3=m,inertia_density_kg_m3=j))
        start = end
    if start!=1.:
        raise ValueError("The last zone must end at 1")
    return rows
