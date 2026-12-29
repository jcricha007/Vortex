"""Reduced rotating-frame transient with quasi-steady moving blade sections."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from .case import number
from .disk import Disk
from .dynamics import matrices,basis
from .rotating import discretize,interpolate,read_grip,reference,save


KEYS = ("time_rev","speed_fraction","collective_delta_deg","cos_deg","sin_deg","inflow_delta_m_s","hub_axial_m_s2")


def schedule(program,c,samples):
    """Cosine transitions with analytic shaft acceleration and integrated azimuth."""
    if not isinstance(program,list) or not 2<=len(program)<=128 or any(set(a)!=set(KEYS) for a in program):
        raise ValueError("Supply a sequence of complete commands")
    a = np.array([[number(r[k],k) for k in KEYS] for r in program])
    grid = a[:,0]
    if (type(samples)!=int or not 32<=samples<=4096 or grid[0]!=0 or np.any(a[0,1:]!=0)
            or np.min(np.diff(grid))*samples<4 or max(grid)*samples>200000
            or min(a[:,1])<0 or max(a[:,1])>1.5 or max(abs(a[:,2:5]).ravel())>20):
        raise ValueError("Start at rest, check speed and pitch, and resolve every command with four or more steps")
    u = np.linspace(0.,grid[-1],int(np.ceil(grid[-1]*samples))+1)
    i = np.searchsorted(grid,u).clip(1,len(grid)-1)
    h = np.diff(grid)
    t = (u-grid[i-1])/h[i-1]
    interp = .5*(1-np.cos(np.pi*t))
    values = a[i-1,1:]+interp[:,None]*(a[i,1:]-a[i-1,1:])
    speed = a[:,1]
    delta = np.diff(speed)[i-1]
    rate = c.rpm/60
    alpha = c.rotation*c.omega*rate*.5*np.pi*np.sin(np.pi*t)*delta/h[i-1]
    turns = np.r_[0.,np.cumsum(.5*(speed[1:]+speed[:-1])*h)]
    azimuth = np.radians(c.phase_deg)+c.rotation*2*np.pi*(turns[i-1]+h[i-1]*(
        speed[i-1]*t+.5*delta*(t-np.sin(np.pi*t)/np.pi)))
    return u/rate,values,alpha,azimuth


def wake(run,ref):
    data = (run/"rings.csv").read_bytes()
    if hashlib.sha256(data).hexdigest()!=ref["inputs_sha256"]["rings.csv"]:
        raise ValueError("Source wake changed")
    rows = list(csv.DictReader(data.decode("utf-8-sig").splitlines()))
    a = np.array([[float(r[k]) for k in ("r_over_R","axial_m_s","swirl_m_s")] for r in rows])
    if (len(a)!=len(ref["radii"]) or not np.isfinite(a).all()
            or not np.allclose(a[:,0]*ref["case"].radius_m,ref["radii"],rtol=1.e-10,atol=1.e-12)):
        raise ValueError("Mismatched wake stations")
    return a[:,1:]


def zcross(x):
    return np.stack([-x[...,1],x[...,0],np.zeros_like(x[...,0])],axis=-1)


class Reduced:
    """Mass-normalized Galerkin approximation in the undeformed rotating frame."""
    def __init__(self,ref,material,grip,divisions,count,damping):
        self.c = c = ref["case"]
        self.disk = Disk(c)
        blade,_ = discretize(ref,material,divisions,grip)
        self.blade = blade
        zero = np.zeros_like(blade.center)
        rest = blade.solve(zero,0.,steps=1)
        a = matrices(blade,rest)
        idx = blade.free.ravel()
        spin = blade.state(rest["q"],zero,c.omega**2)
        k = spin["tangent"][np.ix_(idx,idx)]
        freq,V = basis(k,a["M"],count)
        self.freq = freq
        self.K0 = V.T@a["K"]@V
        self.Kspin = np.diag(freq**2)-self.K0
        self.C = np.diag(2*damping*freq)
        self.G = V.T@a["G"]@V
        self.spin = -V.T@spin["residual"][blade.free]
        self.m = blade.weights[:,:4].reshape(-1)
        self.x = a["positions"][:,:4].reshape(-1,3)
        J = a["velocity"]@V
        self.D = J[:,:4].reshape(-1,3,count)
        self.euler = np.einsum("i,ijk,ij->k",self.m,self.D,zcross(self.x))
        self.base = self.m@self.D[:,2]
        self.tip = self.D[-4:].mean(axis=0)
        angle = np.zeros((*blade.free.shape,count))
        angle[blade.free] = V
        self.pin = angle[2,0] if grip else np.zeros(count)
        self.stop = grip[0]["stop_deg"] if grip else None
        frame = np.concatenate([np.zeros((1,3,count)),np.cumsum(angle,axis=0)])
        root = blade.first
        span = blade.center[root:,0]
        self.angle = interpolate(span,frame[root:],self.disk.r)
        self.pressure = interpolate(span,blade.pressure[root:],self.disk.r)
        self.H = interpolate(span,J[root:,4],self.disk.r)
        self.root = np.array([span[0],0.,0.])

    def air(self,q,v,ratio,pitch,extra,induced):
        from scipy.spatial.transform import Rotation
        c,d = self.c,self.disk
        speed = c.rotation*c.omega*ratio
        delta = self.H@q
        relative = np.column_stack((speed*delta[:,1],ratio*induced[:,1]-speed*(d.r+delta[:,0]),
                                    ratio*induced[:,0]+extra))-self.H@v
        frames = Rotation.from_rotvec(self.angle@q).as_matrix()
        y,z = frames[:,:,1],frames[:,:,2]
        tangential = -c.rotation*np.sum(relative*y,axis=1)
        axial = np.sum(relative*z,axis=1)
        if np.max(abs(relative))<1.e-12:
            return np.zeros_like(q),np.zeros_like(delta),0.,0,0.,0
        a = d.loads(axial,c.omega*d.r-tangential,np.radians(pitch))
        forces = -(z*a["dT_N"][:,None]+y*(c.rotation*a["dQ_Nm"]/d.r)[:,None])/c.blade_count
        flagged = (a["polar_limited"] | (a["polar_confidence"]<.8) | (tangential<=0))
        return (np.einsum("ijk,ij->k",self.H,forces),forces,float(min(a["Re"])),int(flagged.sum()),
                float(max(a["mach"])),int((tangential<=0).sum()))

    def reaction(self,q,v,acc,omega,alpha,base,forces):
        """Inertial load of every satellite and external air force about the blade root."""
        y = self.x+self.D@q
        absolute = (self.D@acc+2*omega*zcross(self.D@v)+alpha*zcross(y)
                    +omega**2*zcross(zcross(y))+np.array([0.,0.,base]))
        inertia = -self.m[:,None]*absolute
        f = forces.sum(axis=0)+inertia.sum(axis=0)
        m = (np.cross(y-self.root,inertia).sum(axis=0)
             +np.cross(self.pressure+self.H@q-self.root,forces).sum(axis=0))
        return f,m


def step(q,v,a,h,K,C,drive,load):
    """Newmark average acceleration. Iterate the velocity-dependent air force to closure."""
    u = q+h*v+.25*h*h*a
    w = v+.5*h*a
    effective = np.eye(len(q))+.5*h*C+.25*h*h*K
    rhs = drive-K@u-C@w
    trial = a
    for j in range(16):
        q1 = u+.25*h*h*trial
        v1 = w+.5*h*trial
        aero = load(q1,v1)
        residual = rhs+aero[0]-effective@trial
        error = np.linalg.norm(residual)
        if error<=1.e-8*max(1.,np.linalg.norm(rhs),np.linalg.norm(aero[0])):
            return q1,v1,trial,aero,j+1,float(error)
        trial = trial+np.linalg.solve(effective,residual)
    raise ValueError("Transient step did not converge. Increase samples per revolution")


def analyze(ref,material,program,induced,grip=None,*,samples=192,divisions=32,count=4,damping=.02):
    c = ref["case"]
    time,commands,alpha,azimuth = schedule(program,c,samples)
    if (type(count)!=int or not 1<=count<=24 or not 0<=damping<=.3 or not 4<=divisions<=120
            or np.shape(induced)!=(len(ref["radii"]),2) or not np.isfinite(induced).all()):
        raise ValueError("Invalid mode count, damping, resolution or induced velocity")
    model = Reduced(ref,material,grip,divisions,count,damping)
    h = time[1]
    if h*max(model.freq)>np.pi/2:
        raise ValueError("Resolve the fastest retained mode with at least four samples per cycle")
    np.linalg.cholesky(model.K0+model.Kspin*max(commands[:,0])**2)
    q,v,a = np.zeros((3,count))
    rows = []
    for i,(t,cmd,domega,psi) in enumerate(zip(time,commands,alpha,azimuth)):
        ratio,collective,cosine,sine,inflow,base = cmd
        omega = c.rotation*c.omega*ratio
        pitch = collective+cosine*np.cos(psi)+sine*np.sin(psi)
        K = model.K0+ratio**2*model.Kspin+.5*domega*model.G
        C = model.C+omega*model.G
        drive = ratio**2*model.spin-domega*model.euler-base*model.base

        def load(x,y):
            return model.air(x,y,ratio,pitch,inflow,induced)

        if i:
            q,v,a,air,it,error = step(q,v,a,h,K,C,drive,load)
        else:
            air,it,error = load(q,v),0,0.
        _,forces,re,limited,mach,reversed_count = air
        actual = c.collective_deg+pitch-np.degrees(model.pin@q)
        if model.stop and abs(actual)>=model.stop:
            raise ValueError(f"Pitch stop reached at {t:g} seconds")
        tip = model.tip@q
        angle = float(np.max(np.linalg.norm(model.angle@q,axis=1)))
        if not np.isfinite(q).all() or angle>.3 or np.linalg.norm(tip)>.2*c.radius_m:
            raise ValueError(f"Motion exceeds reduced model at {t:g} seconds")
        f,m = model.reaction(q,v,a,omega,domega,base,forces)
        rows.append(dict(time_s=float(t),rpm=float(ratio*c.rpm),azimuth_deg=float(np.degrees(psi)),
                         alpha_rad_s2=float(domega),pitch_deg=float(actual),air_axial_N=float(forces[:,2].sum()),
                         tip_m=float(np.linalg.norm(tip)),tip_axial_m=float(tip[2]),tip_edge_m=float(tip[1]),
                         max_angle_deg=float(np.degrees(angle)),pull_N=float(f[0]),edge_N=float(f[1]),
                         axial_N=float(f[2]),torsion_Nm=float(m[0]),flap_Nm=float(m[1]),edge_Nm=float(m[2]),
                         min_Re=re,limited_strips=limited,reversed_strips=reversed_count,
                         max_mach=mach,iterations=it,residual=error))
    peaks = {}
    for key in ("tip_m","tip_axial_m","tip_edge_m","pull_N","torsion_Nm","flap_Nm","edge_Nm"):
        r = max(rows,key=lambda s:abs(s[key]))
        peaks[key] = dict(value=r[key],time_s=r["time_s"],rpm=r["rpm"])
    reasons = []
    for key,threshold,note in (("limited_strips",0,"Polar coverage or reverse flow"),
                               ("max_mach",.3,"Compressibility"),("max_angle_deg",5.,"Section rotation")):
        if max(r[key] for r in rows)>threshold:
            reasons.append(note)
    if peaks["tip_m"]["value"]>.1*c.radius_m:
        reasons.append("Large motion")
    if h*max(model.freq)>.2*np.pi:
        reasons.append("Fewer than ten samples per highest nominal mode period")
    report = dict(schema="vortex.blade-transient/1",inputs_sha256=ref["inputs_sha256"],pose=ref["pose"],
                  program=program,samples=samples,dt_s=float(h),divisions=divisions,retained=count,damping=damping,
                  basis_Hz=(model.freq/(2*np.pi)).tolist(),nominal_rpm=c.rpm,rotation=c.rotation,
                  hardware=grip[0] if grip else None,support=grip[1] if grip else None,material=material,
                  peaks=peaks,steps=len(time)-1,limited_steps=sum(r["limited_strips"]>0 for r in rows),
                  reversed_steps=sum(r["reversed_strips"]>0 for r in rows),max_iterations=max(r["iterations"] for r in rows),
                  max_residual=max(r["residual"] for r in rows),status="review" if reasons else "screen",
                  reasons=reasons,warnings=ref["warnings"],
                  scope="Single blade, small elastic motion, speed-scaled steady induction, quasi-steady sections. "
                        "Illustrative modal damping. Excludes dynamic stall, wake memory and impact.")
    return report,rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","material","program"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--grip",type=Path)
    parser.add_argument("--katana-root",type=Path)
    parser.add_argument("--samples",type=int,default=192)
    parser.add_argument("--divisions",type=int,default=32)
    parser.add_argument("--count",type=int,default=4)
    parser.add_argument("--damping",type=float,default=.02)
    a = parser.parse_args()
    ref = reference(a.run,a.katana)
    data,rows = analyze(ref,json.loads(a.material.read_bytes()),json.loads(a.program.read_bytes()),
                        wake(a.run,ref),read_grip(a.katana,ref,a.grip,a.katana_root),samples=a.samples,
                        divisions=a.divisions,count=a.count,damping=a.damping)
    save(a.out,data,{"history":rows})
    print(data["status"],data["reasons"],data["peaks"]["tip_m"])
