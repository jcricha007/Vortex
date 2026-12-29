"""Condense the matching KATANA spindle, barrel or fork and seated pin to rotational joints."""
import hashlib
import json
import math
from types import SimpleNamespace

import numpy as np

from .case import number
from .spin import Blade


def hardware(katana,pose):
    """Query the installed KATANA geometry model. No code in the handoff is executed."""
    from katana_app.session import Document
    from katana_app.pose import cad_pose_hash
    from katana_app.spindle_service import sizes,allowance
    from katana_app.tubular_grip import populate
    folder = katana/"cad"
    manifest = json.loads((folder/"manifest.json").read_bytes())
    raw = (folder/"project.katana").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest!=manifest["files"]["project.katana"]["sha256"]:
        raise ValueError("KATANA grip source changed")
    doc = Document.from_dict(json.loads(raw))
    p = doc.project
    if (p.geometry_hash()!=manifest["geometry_hash"] or cad_pose_hash(p,doc.operating_point)!=pose
            or manifest["cad_pose_hash"]!=pose):
        raise ValueError("Use the same KATANA project and solved pose for the grip")
    h = p.hardware
    if not h or not h.travel_fit or not h.stop_deg:
        raise ValueError("Expected KATANA travel hardware and spindle stops")
    journal,seat,shoulder,_ = sizes(p)
    fit = allowance(p)
    barrel = None
    if h.tubular_grips:
        part = SimpleNamespace(solids=[],cuts=[])
        populate(part,lambda x,y,z:(x,y,z),p)
        barrel = part.solids[0]
    return dict(project_sha256=digest,style="tubular" if barrel else "fork",
                journal_mm=journal,seat_mm=seat,shoulder_mm=shoulder,root_mm=p.root_offset_mm,
                pin_mm=p.root_offset_mm+p.root_bore_offset_mm,pin_diameter_mm=p.bore_diameter_mm,
                gap_mm=h.grip_gap_mm,width_mm=h.grip_width_mm,plate_mm=h.plate_thickness_mm,
                pin_end_mm=h.pin_end_margin_mm,clearance_mm=fit["nominal_gaps_mm"]["blade_pin"],
                stop_deg=fit["minimum_stop_deg"],collective_deg=doc.operating_point.collective_deg),barrel


def moments(y,h,barrel):
    """Area moments of opposing jaws or a turned tube in local mm coordinates."""
    gap = h["gap_mm"]/2
    if barrel is None:
        width = h["width_mm"]
        # A conservative-width rectangular fork approximation in the pin region.
        if y>h["pin_mm"]-h["pin_diameter_mm"]/2:
            width -= h["pin_diameter_mm"]
        height = gap+h["plate_mm"]
        return np.array([2*width*(height**3-gap**3)/3,
                         (height-gap)*width**3/6])*1.e-12
    ys,rs = np.array(barrel.profile).T
    radius = np.interp(y,ys,rs)
    inner = h["journal_mm"]-.02 if y<=h["root_mm"]+.3 else 0.
    if y<=barrel.slot-gap:
        return np.full(2,math.pi*(radius**4-inner**4)/4*1.e-12)
    bottom = math.sqrt(max(0.,gap**2-max(0.,barrel.slot-y)**2))
    top = min(radius,barrel.depth+(barrel.clearance-1-barrel.depth)
              *np.clip((barrel.flat-y)/(barrel.flat-barrel.ramp),0.,1.))
    if bottom>=top:
        raise ValueError("Grip slot removes the load path")
    # Integrate strips of both jaws. The radial pin hole projects into the x width.
    u,w = np.polynomial.legendre.leggauss(20)
    z = bottom+(top-bottom)*.5*(u+1)
    outer = np.sqrt(np.maximum(0.,radius**2-z**2))
    pin = math.sqrt(max(0.,(h["pin_diameter_mm"]/2)**2-(h["pin_mm"]-y)**2))
    cut = np.minimum(outer,np.maximum(pin,np.sqrt(np.maximum(0.,inner**2-z**2))))
    return 2*(top-bottom)*1.e-12*np.array([w@((outer-cut)*z**2),w@(outer**3-cut**3)/3])


def support(h,barrel,spec):
    keys = ("spindle_E_pa","grip_E_pa","pitch_Nm_rad","flap_Nm_rad","edge_Nm_rad")
    if not isinstance(spec,dict) or set(spec)!=set(keys):
        raise ValueError("Supply spindle and grip moduli, pitch, flap and edge joint stiffness")
    steel,metal,pitch,flap,edge = (number(spec[k],k) for k in keys)
    a,b,c = h["seat_mm"],h["shoulder_mm"],h["pin_mm"]
    if (not 0<a<b<h["root_mm"]<c or min(steel,metal,pitch,flap,edge,h["journal_mm"])<=0
            or h["pin_diameter_mm"]>=h["width_mm"] or h["clearance_mm"]<0):
        raise ValueError("Invalid grip dimensions or joint stiffness")
    # Pitch is set by the pitch control path. Use only transverse compliance
    # for the journal and the two jaws, then put the seated joint at the pin.
    journal = steel*math.pi*(.001*h["journal_mm"])**4/(4*.001*(b-a))
    cuts = list(np.linspace(b,c,41))+[c-h["pin_diameter_mm"]/2]
    if barrel is not None:
        cuts.extend(y for y,_ in barrel.profile)
        cuts.extend([barrel.slot,barrel.slot-barrel.gap,barrel.ramp,barrel.flat])
    x = sorted(set(t for t in cuts if b<=t<=c))
    inv = np.zeros(2)
    for lo,hi in zip(x,x[1:]):
        I = moments(.5*(lo+hi),h,barrel)
        if min(I)<=0 or not np.isfinite(I).all():
            raise ValueError("Invalid grip inertia")
        inv += .001*(hi-lo)/(metal*I)
    angle = math.radians(h["collective_deg"])
    C,S = math.cos(angle),math.sin(angle)
    transform = np.array([[C,S],[-S,C]])
    stiffness = np.zeros((3,3,3))
    # Positive blocks throughout. The first two pitch DOFs are eliminated
    # before solving, so only the seated pitch spring contributes work.
    stiffness[:2,0,0] = pitch
    stiffness[0,1:,1:] = np.eye(2)*journal
    stiffness[1,1:,1:] = transform@np.diag(1/inv)@transform.T
    stiffness[2] = np.diag([pitch,flap,edge])
    return np.array([(a+b)/2,(b+c)/2,c])*.001,stiffness


def attach(blade,grip):
    """Add massless upstream joints. Lock the blade length captured between jaws."""
    h,spec,barrel = grip
    radii,K = support(h,barrel,spec)
    if abs(blade.center[0,0]-.001*h["root_mm"])>1.e-7:
        raise ValueError("Grip and blade roots differ")
    pivots = np.column_stack((radii,np.zeros((3,2))))
    line = np.array([[x*.001,0,0] for x in (h["seat_mm"],h["shoulder_mm"],h["pin_mm"])])
    attached = Blade(np.vstack((line,blade.center)),np.vstack((line,blade.pressure)),
                     np.r_[np.zeros(3),blade.mass],np.concatenate((np.zeros((3,2,2)),blade.second)),
                     np.concatenate((K,blade.stiffness)),np.vstack((pivots,blade.pivot)))
    attached.first = 3
    attached.free[:2,0] = False
    attached.free[3+np.flatnonzero(blade.pivot[:,0]<capture(h))] = False
    return attached


def capture(h):
    return .001*(h["pin_mm"]+h["pin_end_mm"])


def response(blade,state,grip):
    h,spec,_ = grip
    q = state["q"][:3]
    pitch = float(h["collective_deg"]-math.degrees(q[2,0]))
    f,m = np.split(state["wrench"][0],2)
    moments = m-np.cross(state["joints"][2],f)
    diameter = .001*h["pin_diameter_mm"]
    # Average double shear from the in-plane resultant only. No local contact solution.
    axis = state["frames"][3]@np.array([0.,math.sin(math.radians(h["collective_deg"])),
                                          math.cos(math.radians(h["collective_deg"]))])
    shear = float(np.linalg.norm(np.cross(f,axis)))
    return dict(joint_rotations_deg=np.degrees(q).tolist(),pin_force_N=f.tolist(),
                moment_about_pin_Nm=moments.tolist(),pitch_deg=pitch,
                stop_margin_deg=h["stop_deg"]-abs(pitch),pin_shear_N=shear,
                average_pin_double_shear_Pa=shear/(math.pi*diameter**2/2),
                average_jaw_bearing_Pa=shear/(2*diameter*.001*h["plate_mm"]),
                journal_and_grip_energy_J=float(.5*np.einsum("ij,ijk,ik",q,blade.stiffness[:3],q)))
