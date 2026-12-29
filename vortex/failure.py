"""Ply stress recovery and radial equilibrium of nested sublaminates."""
import argparse
import json
from pathlib import Path

import numpy as np

from .beam import properties
from .case import number
from .laminate import lamina,zones
from .recovery import replay
from .rotating import interpolate,save


def indices(stress, limits):
    keys = ("Xt_pa","Xc_pa","Yt_pa","Yc_pa","S_pa","interaction")
    if set(limits)!=set(keys):
        raise ValueError("Strengths require five positive magnitudes and normalized interaction")
    xt,xc,yt,yc,s,i = [number(limits[k],k) for k in keys]
    if min(xt,xc,yt,yc,s)<=0 or abs(i)>=1:
        raise ValueError("Nonpositive allowable or nonconvex interaction")
    x,y,t = np.moveaxis(stress,-1,0)
    ratios = np.stack([np.maximum(x/xt,-x/xc),np.maximum(y/yt,-y/yc),abs(t)/s],axis=-1)
    linear = (1/xt-1/xc)*x+(1/yt-1/yc)*y
    a,b = x/np.sqrt(xt*xc),y/np.sqrt(yt*yc)
    tw = linear+a*a+b*b+2*i*a*b+(t/s)**2
    return ratios,tw


def local(stress, angle):
    """Transform membrane stresses including physical shear into the ply frame."""
    a = np.radians(angle)
    m,n = np.cos(a),np.sin(a)
    return stress@np.array([[m*m,n*n,2*m*n],[n*n,m*m,-2*m*n],[-m*n,m*n,m*m-n*n]]).T


def shear(left, right, dr):
    """Balance axial stress resultants and outward inertia per perimeter sector."""
    if dr<=0:
        raise ValueError("Need increasing radii")
    n0,b0,l0 = left
    n1,b1,l1 = right
    return ((n1-n0)/dr+.5*(b0+b1))/(.5*(l0+l1))


def recover(ref, blade, state, material, strengths):
    layers = zones(material)
    if ("zones" not in material or set(strengths)!={"label","allowables","interface_shear_pa"}
            or not isinstance(strengths["label"],str) or not strengths["label"].strip()):
        raise ValueError("Supply a zoned laminate and labeled strengths")
    limit = number(strengths["interface_shear_pa"],"interface shear")
    if limit<=0:
        raise ValueError("Positive interface strength required")
    x = blade.center[blade.first:,0]
    mid = (x[1:]+x[:-1])*.5
    rings = interpolate(ref["span"],ref["profiles"],mid)
    ends = [x[0]+z["end"]*(x[-1]-x[0]) for z in layers]
    plies,interfaces = [],[]
    previous = {}
    for j,(r,h,ring) in enumerate(zip(mid,np.diff(x),rings)):
        k = j+blade.first
        if not blade.free[k].all():
            previous.clear()
            continue
        z = int(np.searchsorted(ends,r))
        area,p,I = properties(ring)
        edge = np.roll(p,-1,axis=0)-p
        length = np.linalg.norm(edge,axis=1)
        active = length>1.e-12
        edge,length,p = edge[active],length[active],p[active]
        cross = p[:,0]*edge[:,1]-p[:,1]*edge[:,0]
        tangent = edge/length[:,None]*np.sign(cross.sum())
        point = p+.5*edge
        # Secant rotations give curvature over the flexible interval.
        twist,ky,kz = state["q"][k]/h
        axis = state["frames"][k,:,0]+state["frames"][k+1,:,0]
        axis /= np.linalg.norm(axis)
        axial = state["wrench"][k+1,:3]@axis/(layers[z]["E_area_pa"]*area)
        acc = ref["case"].omega**2*(state["joints"][k,:2]@axis[:2])
        # Matching-ellipse shear field integrates to G * (4 det(I)/tr(I)) * twist.
        shear_field = 2*twist*np.column_stack((-point[:,1],point[:,0]))@I/np.trace(I)
        gamma = np.sum(shear_field*tangent,axis=1)
        n = np.zeros(len(p))
        body = np.zeros(len(p))
        outer = 1.
        for b,band in enumerate(material["zones"][z]["bands"],1):
            stack = band["plies"]
            t = np.array([ply["thickness_m"] for ply in stack])
            q,rho = zip(*(lamina(material["materials"][a["material"]],a["angle_deg"]) for a in stack))
            A = np.einsum("i,ijk->jk",t,q)
            bounds = outer-(outer-band["inner_scale"])*np.r_[0.,np.cumsum(t)/sum(t)]
            outer = band["inner_scale"]
            for i,a in enumerate(stack):
                hi,lo = bounds[i:i+2]
                # At both ply faces for failure. Use the sector centroid for equilibrium.
                scale = np.array([hi,lo,2*(hi*hi+hi*lo+lo*lo)/(3*(hi+lo))])[:,None]
                ex = axial+scale*(ky*point[:,1]-kz*point[:,0])
                strain = np.stack([ex,-A[0,1]/A[1,1]*ex,scale*gamma],axis=-1)
                stress = strain@q[i].T
                ply = local(stress[:2],a["angle_deg"])
                ratios,tw = indices(ply,strengths["allowables"][a["material"]])
                side,sector,mode = np.unravel_index(np.argmax(ratios),ratios.shape)
                key = dict(zone=z+1,band=b,ply=i+1)
                plies.append(dict(**key,radius_m=float(r),angle_deg=a["angle_deg"],material=a["material"],
                    max_stress=float(ratios.max()),component=("fiber","transverse","shear")[mode],
                    sector=int(sector),face=("outer","inner")[side],sigma1_pa=float(ply[side,sector,0]),
                    sigma2_pa=float(ply[side,sector,1]),tau12_pa=float(ply[side,sector,2]),
                    tsai_wu=float(tw.max()),tsai_wu_sector=int(tw.argmax()%len(p)),
                    tsai_wu_face=("outer","inner")[tw.argmax()//len(p)]))
                dA = .5*np.abs(cross)*(hi*hi-lo*lo)
                n += dA*stress[2,:,0]
                body += dA*rho[i]*acc
                if lo<1.e-10:
                    continue
                # Do not difference across a ply drop, capture boundary or a different airfoil topology.
                idx = (z,b,i,len(n))
                current = (n.copy(),body.copy(),length*lo)
                if idx in previous:
                    r0,left = previous[idx]
                    tau = shear(left,current,r-r0)
                    sector = int(np.argmax(abs(tau)))
                    interfaces.append(dict(**key,radius_m=float((r+r0)*.5),sector=sector,
                                           shear_pa=float(tau[sector]),ratio=float(abs(tau[sector])/limit)))
                previous[idx] = r,current
    if not plies or not interfaces:
        raise ValueError("Insufficient adjacent flexible laminate sections")
    return plies,interfaces


def analyze(ref,blade,state,material,strengths):
    plies,interfaces = recover(ref,blade,state,material,strengths)
    result = dict(schema="vortex.ply-screen/1",strengths=strengths,
                  max_stress=max(plies,key=lambda r:r["max_stress"]),
                  tsai_wu=max(plies,key=lambda r:r["tsai_wu"]),
                  interface=max(interfaces,key=lambda r:r["ratio"]),
                  ply_rows=len(plies),interface_rows=len(interfaces),
                  scope="Illustrative first-ply and interlaminar shear screen. No peel, damage, ply-drop or joint solution.")
    result["exceeded"] = [k for k,col in (("max_stress","max_stress"),("tsai_wu","tsai_wu"),
                                          ("interface","ratio")) if result[k][col]>=1]
    return result,dict(plies=plies,interfaces=interfaces)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","coupled","strengths"):
        p.add_argument(name,type=Path)
    p.add_argument("--katana-root",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    ref,b,state,_,meta = replay(a.run,a.katana,a.coupled,a.katana_root)
    report,tables = analyze(ref,b,state,meta["material"],json.loads(a.strengths.read_bytes()))
    save(a.out,{**meta,**report},tables)
    print("Indices at or above one",report["exceeded"])
