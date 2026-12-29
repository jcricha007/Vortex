"""Steady finite-rotation analysis on one verified KATANA blade."""
import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .anvil import read_run, verify_export
from .beam import properties
from .laminate import zones
from . import grip as support
from .map_source import eligible
from .output import csv_text
from .spin import Blade
from .surface import assembly,rotate


def reference(run,katana):
    c,_,strips,meta = read_run(run,1,1)
    if len(c.stages())!=1 or c.wake_enabled:
        raise ValueError("Choose one steady rotor")
    if (run.parent/"map.json").exists() or run.name.startswith("point-"):
        eligible(run,c)
    receipt = verify_export(katana,c)
    cad = katana/"cad"
    rings = rotate(assembly(c,cad)[0],-math.radians(c.phase_deg))
    sections = json.loads((cad/"manifest.json").read_bytes())["sections"]
    span = rings[:,:,0].mean(axis=1)
    if (np.ptp(rings[:,:,0],axis=1).max()>1.e-7 or abs(span[-1]-c.radius_m)>1.e-7
            or not np.isfinite(rings).all() or np.min(np.diff(span))<=1.e-9):
        raise ValueError("Use increasing radial CAD sections with a matching tip")
    span[-1] = c.radius_m
    chord,quarter = [],[]
    for ring,record in zip(rings,sections,strict=True):
        le = ring[record["leading_edge_index"],1:]
        te = .5*(ring[record["trailing_edge_upper_index"],1:]+ring[record["trailing_edge_lower_index"],1:])
        chord.append(te-le)
        quarter.append(.75*le+.25*te)
    return dict(case=c,span=span,profiles=rings[:,:,1:],chord=np.array(chord),quarter=np.array(quarter),
                radii=np.array([r["r_m"] for r in strips]),
                forces=np.array([[0.,r["tangent_N_m"]*r["dr_m"],r["axial_N_m"]*r["dr_m"]] for r in strips]),
                inputs_sha256=meta["inputs_sha256"],pose=receipt["cad_pose_hash"],warnings=meta["warnings"])


def interpolate(x,y,r):
    if (not np.isfinite(r).all() or min(r)<x[0]-1.e-10 or max(r)>x[-1]+1.e-10):
        raise ValueError("Station outside the blade")
    j = np.searchsorted(x,r).clip(1,len(x)-1)
    t = ((r-x[j-1])/(x[j]-x[j-1])).reshape((-1,)+(1,)*(y.ndim-1))
    return y[j-1]+t*(y[j]-y[j-1])


def discretize(ref,material,divisions,grip=None):
    if type(divisions)!=int or not 4<=divisions<=400:
        raise ValueError("Choose 4 to 400 radial divisions")
    layers = zones(material)
    span = ref["span"]
    ends = np.array([span[0]+z["end"]*(span[-1]-span[0]) for z in layers])
    anchors = np.unique(np.r_[span,ends[:-1]])
    if grip:
        end = support.capture(grip[0])
        if not span[0]<end<span[-1]:
            raise ValueError("Grip must end inside the blade span")
        anchors = np.unique(np.r_[anchors,end])
    anchors = anchors[np.r_[True,np.diff(anchors)>1.e-11]]
    extra = [x for x in np.linspace(span[0],span[-1],divisions+1) if min(abs(anchors-x))>1.e-8*span[-1]]
    x = np.sort(np.r_[anchors,extra])
    rings = interpolate(span,ref["profiles"],x)
    chord = np.column_stack((np.zeros(len(x)),interpolate(span,ref["chord"],x)))
    pressure = np.column_stack((x,interpolate(span,ref["quarter"],x)))
    center = np.column_stack((x,[ring[0]-properties(ring)[1][0] for ring in rings]))
    mass = np.zeros(len(x))
    second = np.zeros((len(x),2,2))
    joints = []
    # Integration of nodal mass and inverse section rigidity on the same radial intervals.
    u,w = np.polynomial.legendre.leggauss(4)
    for i,h in enumerate(np.diff(x)):
        layer = layers[np.searchsorted(ends,x[i]+h*.5)]
        E,G = layer["E_bending_pa"],layer["G_torsion_pa"]
        compliance = np.zeros((3,3))
        for a,weight in zip((1+u)*.5,w*h*.5):
            area,_,I = properties((1-a)*rings[i]+a*rings[i+1])
            J = 4*np.linalg.det(I)/np.trace(I)  # ellipse with matching second moments
            stiffness = np.zeros((3,3))
            stiffness[0,0] = G*J
            stiffness[1:,1:] = E*np.array([[I[1,1],-I[1,0]],[-I[0,1],I[0,0]]])
            compliance += weight*np.linalg.inv(stiffness)
            for k,t in ((i,1-a),(i+1,a)):
                mass[k] += t*weight*layer["density_kg_m3"]*area
                second[k] += t*weight*layer["inertia_density_kg_m3"]*I
        joints.append(np.linalg.inv(compliance))
    pivot = (center[1:]+center[:-1])*.5
    blade = Blade(center,pressure,mass,second,np.array(joints),pivot)
    return (support.attach(blade,grip) if grip else blade),chord


def project(blade,radii,forces):
    """Linear nodal distribution preserves force and moment on each straight pressure segment."""
    pressure = blade.pressure[blade.first:]
    x = pressure[:,0]
    points = interpolate(x,pressure,radii)
    i = np.searchsorted(x,radii).clip(1,len(x)-1)
    t = (radii-x[i-1])/(x[i]-x[i-1])
    loads = np.zeros_like(blade.pressure)
    np.add.at(loads,blade.first+i-1,(1-t[:,None])*forces)
    np.add.at(loads,blade.first+i,t[:,None]*forces)
    if not np.allclose(np.cross(points,forces).sum(axis=0),np.cross(blade.pressure,loads).sum(axis=0),
                       rtol=1.e-10,atol=1.e-10):
        raise ValueError("Lost aerodynamic moment in projection")
    return loads


def pitch_change(frames,chord,rotation):
    turned = (frames@chord[...,None])[...,0]
    if np.any(np.linalg.norm(turned[:,1:],axis=1)<.5*np.linalg.norm(chord,axis=1)):
        raise ValueError("Chord projection too small")
    return -rotation*np.arctan2(np.cross(chord,turned)[:,0],np.sum(chord*turned,axis=1))


def summary(blade,chord,state,rotation):
    change = np.degrees(pitch_change(state["frames"][blade.first:],chord,rotation))
    delta = (state["center"]-blade.center)[blade.first:]
    n = np.linalg.norm(delta,axis=1)
    x = blade.center[blade.first:,0]
    wrench = state["wrench"][0]
    stations = [dict(radius_m=float(r),radial_m=float(dx),tangent_m=float(dy),axial_m=float(dz),
                     pitch_change_deg=float(p),radial_pull_N=float(f))
                for r,(dx,dy,dz),p,f in zip(x,delta,change,state["wrench"][blade.first:,0],strict=True)]
    return dict(rpm=float(state["omega_rad_s"]*30/math.pi),elements=len(x)-1,
                mass_kg=float(blade.mass.sum()),peak_over_span=float(n.max()/(x[-1]-x[0])),
                max_pitch_change_deg=float(max(abs(change))),root_force_N=wrench[:3].tolist(),
                root_moment_Nm=(wrench[3:]-np.cross([x[0],0,0],wrench[:3])).tolist(),
                strain_energy_J=float(state["energy"]),history=state["history"],stations=stations)


def analyze(ref,material,divisions=48,steps=4,grip=None):
    c = ref["case"]
    blade,chord = discretize(ref,material,divisions,grip)
    loads = project(blade,ref["radii"],ref["forces"])
    data = dict(schema="vortex.rotating/1",inputs_sha256=ref["inputs_sha256"],pose=ref["pose"],
                label=c.name,material=material,zones=zones(material),divisions=divisions,
                rotation=c.rotation,collective_deg=c.collective_deg,
                warnings=ref["warnings"],scope="One representative blade. Finite rotations and fixed strip loads. "
                "Inextensible radial beam with equivalent elliptical torsion. No stress or strength rating.")
    for name,omega in (("stationary",0.),("rotating",c.omega)):
        state = blade.solve(loads,omega,steps=steps)
        data[name] = summary(blade,chord,state,c.rotation)
        if grip:
            data["hardware"],data["support"] = grip[:2]
            data[name]["grip"] = support.response(blade,state,grip)
            if data[name]["grip"]["stop_margin_deg"]<=0:
                raise ValueError("Pitch reaches the grip stop. Review contact before proceeding")
    return data


def save(out,data,tables):
    if out.exists():
        raise ValueError("Choose a fresh output folder")
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        folder = Path(tmp)/"results"
        folder.mkdir()
        (folder/"report.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")
        for name,rows in tables.items():
            (folder/(name+".csv")).write_text(csv_text(rows),encoding="utf8",newline="")
        folder.rename(out)


def read_grip(katana,ref,spec,checkout=None):
    if spec is None:
        if checkout:
            raise ValueError("Use --katana-root with --grip")
        return None
    if checkout:
        from .katana import use_checkout
        use_checkout(checkout)
    h,barrel = support.hardware(katana,ref["pose"])
    return h,json.loads(spec.read_bytes()),barrel


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","material"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--divisions",type=int,default=48)
    parser.add_argument("--steps",type=int,default=4)
    parser.add_argument("--grip",type=Path)
    parser.add_argument("--katana-root",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    a = parser.parse_args()
    try:
        ref = reference(a.run,a.katana)
        data = analyze(ref,json.loads(a.material.read_bytes()),a.divisions,a.steps,
                       read_grip(a.katana,ref,a.grip,a.katana_root))
        save(a.out,data,{k:data[k]["stations"] for k in ("stationary","rotating")})
        print("Peak/span at fixed aerodynamic load",data["stationary"]["peak_over_span"],
              data["rotating"]["peak_over_span"])
    except (OSError,KeyError,TypeError,ValueError,ArithmeticError,ImportError,np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
