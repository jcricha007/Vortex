"""Spin-prestressed single-blade modes with gyroscopic coupling and order tracking."""
import argparse
import json
from pathlib import Path

import numpy as np

from .rotating import discretize,read_grip,reference,save
from .spin import rotations


def jacobians(blade,state):
    """Joint velocity to world velocity of each mass point and each pressure point."""
    _,axes = rotations(state["q"])
    ids,dof = np.nonzero(blade.free)
    direction = axes[ids,:,dof]
    points = state["center"][:,None,:]+blade.offset@state["frames"].transpose(0,2,1)
    arms = points[:,:,None,:]-state["joints"][ids]
    J = np.cross(direction,arms)
    J *= (np.arange(len(points))[:,None,None,None]>ids[None,None,:,None])
    return points,J.transpose(0,1,3,2)


def matrices(blade,state):
    x,J = jacobians(blade,state)
    w = blade.weights[:,:4].reshape(-1)
    D = J[:,:4].reshape(-1,3,J.shape[-1])
    scaled = D*np.sqrt(w)[:,None,None]
    B = scaled.reshape(-1,J.shape[-1])
    M = B.T@B
    C = scaled[:,1].T@scaled[:,0]
    gyro = 2*(C-C.T)
    idx = blade.free.ravel()
    K = state["tangent"][np.ix_(idx,idx)]
    return dict(K=K,M=M,G=gyro,B=B,positions=x,velocity=J)


def basis(K,M,count):
    """Solve M v = lambda K v so zero-inertia grip directions drop out."""
    from scipy.linalg import eigh
    if type(count)!=int or not 1<=count<=len(K):
        raise ValueError("Invalid number of requested modes")
    val,vec = eigh(M,K,subset_by_index=(len(K)-count,len(K)-1))
    if min(val)<=max(0.,max(val)*1.e-13):
        raise ValueError("Too many modes for the independent inertia coordinates")
    return 1/np.sqrt(val[::-1]),vec[:,::-1]/np.sqrt(val[::-1])


def modes(system,omega,count):
    freq,V = basis(system["K"],system["M"],count)
    G = omega*(V.T@system["G"]@V)
    # In mass-normalized coordinates [Omega q, qdot] the generator is skew.
    W = np.diag(freq)
    A = np.block([[np.zeros_like(W),W],[-W,-G]])
    w,v = np.linalg.eigh(-1j*A)
    if len(w[w>0])!=count:
        raise ValueError("Unstable modal basis")
    shape = V@v[count:,count:]
    physical = system["B"]@shape
    physical /= np.linalg.norm(physical,axis=0)
    return w[count:]/(2*np.pi),physical


def crossings(rows,orders):
    """Interpolate signed frequency detuning. Count an exact grid hit only once."""
    hits = []
    last = {}
    for a in rows:
        for order in orders:
            key = a["mode"],order
            y = a["frequency_Hz"]-order*a["rpm"]/60
            if key in last:
                b,z = last[key]
                if y==0 or z*y<0:
                    rpm = b["rpm"]+(a["rpm"]-b["rpm"])*z/(z-y)
                    hits.append(dict(mode=key[0],order=order,rpm=rpm,frequency_Hz=order*rpm/60,
                                     lo_rpm=b["rpm"],hi_rpm=a["rpm"],assurance=a["assurance"]))
            last[key] = a,y
    return sorted(hits,key=lambda h:h["rpm"])


def campbell(blade,rpms,rotation=1,count=6,retained=16,orders=(1,2,3,4,5,6)):
    from scipy.optimize import linear_sum_assignment
    speeds = np.asarray(rpms,float)
    if (speeds.ndim!=1 or not 2<=len(speeds)<=301 or speeds[0]!=0 or not np.isfinite(speeds).all()
            or min(np.diff(speeds))<=0 or rotation not in (-1,1)
            or not 1<=count<=retained<=64 or len(set(orders))!=len(orders) or not orders
            or not all(type(o)==int and 1<=o<=100 for o in orders)):
        raise ValueError("Use increasing speeds from rest, positive unique orders and a valid mode count")
    rows = []
    previous = start = None
    loads = np.zeros_like(blade.center)
    for rpm in speeds:
        omega = rotation*rpm*np.pi/30
        state = blade.solve(loads,omega,start=start,steps=1)
        start = state["q"]
        freq,shape = modes(matrices(blade,state),omega,retained)
        if previous is None:
            order = np.arange(count)
            assurance = np.ones(count)
        else:
            mac = np.abs(previous.conj().T@shape)**2
            _,order = linear_sum_assignment(-mac)
            assurance = mac[np.arange(count),order].clip(0.,1.)
        previous = shape[:,order]
        energy = (np.abs(previous.reshape(-1,3,count))**2).sum(axis=0)
        for i,j in enumerate(order):
            rows.append(dict(rpm=float(rpm),mode=i+1,frequency_Hz=float(freq[j]),
                             assurance=float(assurance[i]),rank=int(j)+1,
                             radial=float(energy[0,i]),edge=float(energy[1,i]),flap=float(energy[2,i])))
    return rows,crossings(rows,orders)


def analyze(ref,material,grip=None,*,divisions=32,steps=24,count=6,retained=16,ratio=1.2,
            orders=(1,2,3,4,5,6)):
    if type(steps)!=int or not 2<=steps<=300 or not 0<ratio<=3 or not 4<=divisions<=120:
        raise ValueError("Invalid Campbell grid")
    c = ref["case"]
    blade,_ = discretize(ref,material,divisions,grip)
    grid = np.linspace(0.,ratio*c.rpm,steps+1)
    rows,hits = campbell(blade,grid,c.rotation,count,retained,orders)
    lowest = min(r["assurance"] for r in rows)
    report = dict(schema="vortex.campbell/1",inputs_sha256=ref["inputs_sha256"],pose=ref["pose"],
                  nominal_rpm=c.rpm,rotation=c.rotation,material=material,divisions=divisions,
                  hardware=grip[0] if grip else None,support=grip[1] if grip else None,
                  count=count,retained=retained,orders=list(orders),max_rpm=float(grid[-1]),steps=steps,
                  min_assurance=lowest,crossings=hits,review_tracking=lowest<.8,
                  scope="Spin-only prestress and Coriolis coupling, one blade. Order crossings are "
                        "candidates. No aerodynamic damping, forced response or multi-blade hub dynamics.")
    return report,rows


def diagram(report,rows):
    """Standalone vector Campbell chart. No plotting dependency."""
    xmax = report["max_rpm"]
    ymax = max(max(r["frequency_Hz"] for r in rows),max(report["orders"])*xmax/60)*1.08
    def x(rpm):
        return 78+820*rpm/xmax
    def y(hz):
        return 465-388*hz/ymax
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 990 530">',
           '<rect width="990" height="530" fill="#101c29"/>',
           '<g font-family="sans-serif" fill="#e5edf6" font-size="13">',
           '<text x="36" y="34" font-size="22">Blade frequencies and shaft orders</text>',
           '<text x="36" y="56">Spin prestress  /  Single blade  /  Circles mark candidate crossings</text>',
           '<text x="452" y="515">Rotor speed (rpm)</text><text x="18" y="81">Hz</text>']
    for a in np.linspace(0,1,6):
        u,v = x(a*xmax),y(a*ymax)
        out.extend([f'<path d="M{u} 77V465M78 {v}H898" stroke="#314254"/>',
                    f'<text x="{u}" y="486" text-anchor="middle">{a*xmax:.0f}</text>',
                    f'<text x="68" y="{v+4}" text-anchor="end">{a*ymax:.1f}</text>'])
    for order in report["orders"]:
        v = y(xmax*order/60)
        out.append(f'<path d="M78 465L898 {v}" stroke="#9aabbd" stroke-dasharray="4 4"/>')
        out.append(f'<text x="907" y="{v+4}">{order}/rev</text>')
    palette = ("#50decc","#f5b350","#70b7ff","#ef96d9","#cfde70","#d4b8ff")
    for mode in range(1,report["count"]+1):
        line = [r for r in rows if r["mode"]==mode]
        pts = " ".join(f'{x(r["rpm"]):.2f},{y(r["frequency_Hz"]):.2f}' for r in line)
        color = palette[(mode-1)%len(palette)]
        out.append(f'<polyline points="{pts}" stroke="{color}" fill="none" stroke-width="2.5">'
                   f'<title>Mode {mode}</title></polyline>')
    for r in report["crossings"]:
        out.append(f'<circle cx="{x(r["rpm"])}" cy="{y(r["frequency_Hz"])}" r="4" fill="#101c29" '
                   f'stroke="white"><title>Mode {r["mode"]}, {r["order"]}/rev, {r["rpm"]:.2f} rpm</title></circle>')
    return "\n".join(out+["</g></svg>"])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","material"):
        p.add_argument(name,type=Path)
    p.add_argument("--grip",type=Path)
    p.add_argument("--katana-root",type=Path)
    p.add_argument("--out",type=Path,required=True)
    for name,default in (("divisions",32),("steps",24),("count",6),("retained",16)):
        p.add_argument("--"+name,type=int,default=default)
    p.add_argument("--ratio",type=float,default=1.2)
    p.add_argument("--orders",type=int,nargs="+",default=list(range(1,7)))
    a = p.parse_args()
    ref = reference(a.run,a.katana)
    report,rows = analyze(ref,json.loads(a.material.read_bytes()),read_grip(a.katana,ref,a.grip,a.katana_root),
                          divisions=a.divisions,steps=a.steps,count=a.count,retained=a.retained,
                          ratio=a.ratio,orders=a.orders)
    save(a.out,report,{"campbell":rows})
    (a.out/"campbell.svg").write_text(diagram(report,rows),encoding="utf8")
    print("Candidate crossings",len(report["crossings"]))
