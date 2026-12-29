"""Nested similar sections with uniaxial, off-axis ply stiffness."""
import math

from .case import number


def section(young,density,shells=None):
    """Return area- and inertia-weighted moduli for concentric material bands."""
    if shells is None:
        return dict(EA_pa=young,EI_pa=young,density=density,bands=[(1.,young)])
    if not isinstance(shells,list) or not 1<=len(shells)<=64:
        raise ValueError("Supply 1 to 64 outer-to-inner reinforcement bands")
    outer = 1.
    ea,ei,mass = 0.,0.,0.
    bands = []
    keys = {"inner_scale","E1_pa","E2_pa","G12_pa","nu12","angle_deg","density_kg_m3"}
    for layer in shells:
        if not isinstance(layer,dict) or set(layer)!=keys:
            raise ValueError("Each band needs inner scale, material constants, angle and density")
        p = {k:number(layer[k],k) for k in keys}
        inner = p["inner_scale"]
        e1,e2,g,nu = (p[k] for k in ("E1_pa","E2_pa","G12_pa","nu12"))
        if (not 0<=inner<outer or min(e1,e2,g,p["density_kg_m3"])<=0
                or nu*nu*e2>=e1 or not -180<=p["angle_deg"]<=180):
            raise ValueError("Check descending scales and stable plane-stress properties")
        angle = math.radians(p["angle_deg"])
        c,s = math.cos(angle)**2,math.sin(angle)**2
        modulus = 1/(c*c/e1+s*s/e2+c*s*(1/g-2*nu/e1))
        ea += modulus*(outer**2-inner**2)
        ei += modulus*(outer**4-inner**4)
        mass += p["density_kg_m3"]*(outer**2-inner**2)
        bands.append((outer,modulus))
        outer = inner
    if outer:
        bands.append((outer,young))
    return dict(EA_pa=ea+young*outer**2,EI_pa=ei+young*outer**4,
                density=mass+density*outer**2,bands=bands)


def support(spec,span):
    if spec is None:
        return None
    if not isinstance(spec,dict) or set(spec)!={"length_m","flap_N_m2","edge_N_m2"}:
        raise ValueError("Specify contact length and both line spring stiffnesses")
    length,kz,kt = (number(spec[k],k) for k in ("length_m","flap_N_m2","edge_N_m2"))
    if not 0<length<span or min(kz,kt)<=0:
        raise ValueError("Use positive line stiffnesses and a contact length shorter than the beam")
    return length,kt,kz
