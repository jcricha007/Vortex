"""Static grip contact on opposed jaw patches and the clearance-fit blade pin."""
import argparse
import json
from pathlib import Path

import numpy as np

from .case import number
from .recovery import replay
from .rotating import save
from .spin import skew


def patches(h,n):
    """SI midpoint panels on the contact land and pin cylinder."""
    if type(n)!=int or not 6<=n<=64:
        raise ValueError("Use 6 to 64 panels across each face")
    a,b,w,g,d,c = [.001*number(h[k],k) for k in
                   ("root_mm","pin_mm","width_mm","gap_mm","pin_diameter_mm","clearance_mm")]
    L,R = b-a,.001*number(h["pin_end_mm"],"pin end")
    if not (min(L,R,w/2)>d/2>c>=0 and g>0):
        raise ValueError("Check grip length, width, gap and radial clearance")
    u = (np.arange(n)+.5)/n
    x,y,z = np.meshgrid(u*(L+R)-L,(u-.5)*w,[-g/2,g/2],indexing="ij")
    keep = x*x+y*y>(d/2)**2
    face = np.column_stack((x[keep],y[keep],z[keep]))
    normal = np.zeros_like(face)
    normal[:,2] = np.sign(face[:,2])
    angle,height = np.meshgrid(np.arange(4*n)*(np.pi/(2*n)),(u-.5)*g)
    radial = np.column_stack((np.cos(angle.ravel()),np.sin(angle.ravel()),np.zeros(angle.size)))
    pin = radial*(d/2-c)
    pin[:,2] = height.ravel()
    area = np.r_[np.full(len(face),w*(L+R)/n**2),np.full(len(pin),np.pi*(d-2*c)*g/len(pin))]
    return np.vstack((face,pin)),np.vstack((normal,radial)),area,len(face),c


def solve(h,spec,wrench,n=16):
    """Small relative motion with imposed mean retained preload and Coulomb-limited traction."""
    from scipy.optimize import least_squares
    keys = ("retained_preload_N","friction","face_pa_m","tangential_pa_m","bearing_pa_m")
    if set(spec)!=set(keys):
        raise ValueError("Expected preload, friction and three foundation moduli")
    preload,mu,kn,kt,kb = [number(spec[k],k) for k in keys]
    target = np.array(wrench,float)
    if (not 0<=mu<=2 or min(preload,kn,kt,kb)<=0 or target.shape!=(6,) or
            not np.isfinite(target).all() or abs(target[2])>=2*preload):
        raise ValueError("Invalid contact inputs or normal force exceeds retained clamp")
    x,normal,area,m,gap = patches(h,n)
    length = np.max(abs(x))
    # Columns represent rigid translations and rotations scaled to a common length.
    J = np.concatenate((np.broadcast_to(np.eye(3),(len(x),3,3)),-skew(x)/length),axis=2)
    N = np.einsum("ij,ijk->ik",normal,J)
    normal_map = np.column_stack((N,np.r_[np.ones(m),np.zeros(len(x)-m)]))
    offset = np.r_[np.zeros(m),np.full(len(x)-m,gap)]
    modulus = np.r_[np.full(m,kn),np.full(len(x)-m,kb)]
    required = np.r_[target[:3],target[3:]/length,2*preload]
    scale = max(preload,np.max(abs(required)))
    start = 2*preload/(area[:m].sum()*kn)
    unit = max(start,gap,1.e-6)

    def balance(u,full=False):
        q = u*unit
        pressure = modulus*np.maximum(0.,normal_map@q-offset)
        slip = (J[:m,:2]@q[:6])
        trial = kt*np.linalg.norm(slip,axis=1)
        cap = mu*pressure[:m]
        traction = kt*slip*np.minimum(1.,cap/np.maximum(trial,1.e-30))[:,None]
        shear = np.einsum("ijk,ij,i->k",J[:m,:2],traction,area[:m])
        residual = normal_map.T@(pressure*area)+np.r_[shear,0.]-required
        if full:
            return residual,pressure,trial,cap,traction
        return residual/scale

    guess = np.r_[np.zeros(6),start/unit]
    # A sliding solution can have a flat residual inside the diametral gap.
    # Also try seating the pin along the applied in-plane resultant.
    direction = target[:2]/max(1.e-15,np.linalg.norm(target[:2]))
    seated = guess.copy()
    seated[:2] = direction*(gap+start)/unit
    for initial in (guess,seated):
        fit = least_squares(balance,initial,xtol=1.e-11,ftol=1.e-11,gtol=1.e-11,max_nfev=160)
        residual,p,trial,cap,traction = balance(fit.x,True)
        err = float(abs(residual).max())
        if fit.success and err<=1.e-7*scale:
            break
    else:
        raise ValueError("No equilibrated static contact. Check slip, separation or preload")
    q = fit.x*unit
    if max(abs(q[3:6]))/length>.1 or np.linalg.norm(q[:2])>.25*h["pin_diameter_mm"]*.001:
        raise ValueError("Relative motion exceeds the small-motion contact model")
    bearing = normal[m:].T@(p[m:]*area[m:])
    face = (traction*area[:m,None]).sum(axis=0)
    clamped = p[:m]>0
    slip = clamped & (trial>=cap) & (trial>0)
    # KATANA stores the bore diameter in this hardware record. Clearance is radial.
    diameter = h["pin_diameter_mm"]*.001-2*gap
    pin_force = float(np.linalg.norm(bearing))
    data = dict(load_local=target.tolist(),translation_m=q[:3].tolist(),rotation_rad=(q[3:6]/length).tolist(),
                clamp_approach_m=float(q[6]),pin_diameter_m=diameter,bearing_force_N=bearing.tolist(),
                friction_force_N=face.tolist(),pin_resultant_N=pin_force,pin_peak_pa=float(p[m:].max()),
                jaw_peak_pa=float(p[:m].max()),double_shear_pa=2*pin_force/(np.pi*diameter**2),
                jaw_mean_bearing_pa=pin_force/(2*diameter*h["plate_mm"]*.001),
                face_loads_N=[float(p[:m][s]@area[:m][s]) for s in (x[:m,2]<0,x[:m,2]>0)],
                open_fraction=float(np.mean(~clamped)),sliding_fraction=float(slip.sum()/clamped.sum()),
                force_error_N=float(abs(residual[:3]).max()),moment_error_Nm=float(abs(residual[3:6]).max()*length),
                preload_error_N=float(abs(residual[6])/2))
    rows = [dict(surface=("pin" if i>=m else "upper" if z>0 else "lower"),x_m=float(a),y_m=float(b),
                 z_m=float(z),area_m2=float(area[i]),pressure_pa=float(p[i]),
                 tx_pa=float(traction[i,0]) if i<m else 0.,ty_pa=float(traction[i,1]) if i<m else 0.,
                 condition="open" if p[i]<=0 else "bearing" if i>=m else "sliding" if slip[i] else "sticking")
            for i,(a,b,z) in enumerate(x)]
    return data,rows


def analyze(state, support, spec, panels=16):
    if not support:
        raise ValueError("Coupled run needs a KATANA grip")
    h = support[0]
    angle = np.radians(h["collective_deg"])
    C,S = np.cos(angle),np.sin(angle)
    frame = state["frames"][3]@np.array([[1.,0.,0.],[0.,C,S],[0.,-S,C]])
    f,m = np.split(state["wrench"][0],2)
    load = np.r_[frame.T@f,frame.T@(m-np.cross(state["joints"][2],f))]
    data,rows = solve(h,spec,load,panels)
    return dict(schema="vortex.contact/1",settings=spec,panels=panels,**data,
                scope="Static local screen. Prescribed retained preload, nominal jaw lands, rigid pin and "
                      "linear foundations. Contact compliance is not fed back into the rotating solution."),rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","coupled","settings"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--panels",type=int,default=16)
    parser.add_argument("--katana-root",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    a = parser.parse_args()
    _,_,state,support,meta = replay(a.run,a.katana,a.coupled,a.katana_root)
    data,rows = analyze(state,support,json.loads(a.settings.read_bytes()),a.panels)
    save(a.out,{**meta,**data},{"contact":rows})
    print("Peak bearing pressure, Pa",data["pin_peak_pa"])
