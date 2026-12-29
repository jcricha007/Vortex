"""Reconstruct the elastic equilibrium from a converged coupled run's strip forces."""
import hashlib
import json
from pathlib import Path

import numpy as np

from . import grip
from .rotating import discretize,project,reference


def replay(run: Path, katana: Path, report: Path, checkout=None):
    raw = report.read_bytes()
    src = json.loads(raw)
    ref = reference(run,katana)
    c = ref["case"]
    if (src["schema"]!="vortex.coupled/1" or src["status"]!="screen" or src["reasons"]
            or src["inputs_sha256"]!=ref["inputs_sha256"] or src["pose"]!=ref["pose"]
            or src["blade_count"]!=c.blade_count or src["rotation"]!=c.rotation):
        raise ValueError("Need a matching coupled screen with no outstanding holds")
    support = None
    if src["hardware"] is not None:
        if checkout:
            from .katana import use_checkout
            use_checkout(checkout)
        h,barrel = grip.hardware(katana,ref["pose"])
        if h!=src["hardware"]:
            raise ValueError("Changed grip hardware")
        support = h,src["support"],barrel
    blade,_ = discretize(ref,src["material"],src["divisions"],support)
    r = np.array([s["radius_m"] for s in src["strips"]])
    if r.shape!=ref["radii"].shape or not np.allclose(r,ref["radii"],rtol=0,atol=1.e-11):
        raise ValueError("Different strip grid")
    f = np.array([[s[k] for k in ("Fx_N","Fy_N","Fz_N")] for s in src["strips"]])
    state = blade.solve(project(blade,r,f),c.omega)
    old = src["structure"]
    force,moment = np.split(state["wrench"][0],2)
    moment = moment-np.cross([ref["span"][0],0,0],force)
    if not (np.allclose(np.r_[force,moment],old["root_force_N"]+old["root_moment_Nm"],
                        rtol=1.e-7,atol=1.e-7) and
            np.allclose(state["center"][blade.first:]-blade.center[blade.first:],
                        [[s[k] for k in ("radial_m","tangent_m","axial_m")] for s in old["stations"]],
                        rtol=1.e-6,atol=1.e-8)):
        raise ValueError("Coupled equilibrium cannot be reproduced")
    if support and grip.response(blade,state,support)["stop_margin_deg"]<=0:
        raise ValueError("Grip at stop")
    meta = dict(coupled_sha256=hashlib.sha256(raw).hexdigest(),pose=ref["pose"],
                rpm=c.rpm,material=src["material"],hardware=src["hardware"],warnings=src["warnings"])
    return ref,blade,state,support,meta
