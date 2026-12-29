"""Quasi-steady disk gradient and small-angle blade flapping."""
import math

import numpy as np

from .case import number


def settings(model=None):
    if model is None:
        model = {}
    if not isinstance(model,dict) or set(model)-{"inflow","flap_deg","inertia_kg_m2","hinge_m","first_moment_kg_m","gradient_xy"}:
        raise ValueError("Supply inflow, prescribed flap angles or blade inertia")
    inflow = model.get("inflow","uniform")
    gradients = model.get("gradient_xy")
    if inflow not in ("uniform","linear","fitted") or (inflow=="fitted")!=(gradients is not None):
        raise ValueError("Choose uniform, linear or fitted inflow")
    if gradients is not None:
        if not isinstance(gradients,list) or len(gradients)!=2:
            raise ValueError("Supply both fitted gradients")
        gradients = [number(v,"Gradient") for v in gradients]
    flap = model.get("flap_deg")
    inertia = model.get("inertia_kg_m2")
    if flap is not None:
        if not isinstance(flap,(list,tuple)) or len(flap)!=3 or inertia is not None:
            raise ValueError("Choose three prescribed flap terms or a blade inertia")
        flap = [number(v,"Flap angle") for v in flap]
        if abs(flap[0])+math.hypot(*flap[1:])>12:
            raise ValueError("Peak flapping exceeds the 12 degree small-angle limit")
    if inertia is not None and number(inertia,"Flap inertia")<=0:
        raise ValueError("Enter positive per-blade flap inertia in kg m²")
    hinge = number(model.get("hinge_m",0.),"Hinge radius")
    moment = model.get("first_moment_kg_m")
    if hinge<0 or (moment is not None and number(moment,"First moment")<=0):
        raise ValueError("Use nonnegative hinge radius and positive first moment")
    if (moment is not None)!=(hinge>0 and inertia is not None):
        raise ValueError("Supply the blade first moment only for a solved offset hinge")
    return dict(inflow=inflow,flap_deg=flap,inertia_kg_m2=inertia,hinge_m=hinge,
                first_moment_kg_m=moment,gradient_xy=gradients)


def arguments(parser):
    parser.add_argument("--inflow",choices=["uniform","linear"],default="uniform")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--flap-deg",nargs=3,type=float,metavar=("CONE","COS","SIN"))
    group.add_argument("--inertia-kg-m2",type=float,help="per-blade inertia about the flap hinge")
    parser.add_argument("--hinge-m",type=float,default=0.,help="radial position of flap hinge")
    parser.add_argument("--first-moment-kg-m",type=float,help="per-blade first mass moment about the flap hinge")


def options(args):
    return settings({k:vars(args)[k] for k in settings() if k in vars(args)})


def gradient(speed, normal):
    if not speed:
        return 0.
    # Positive x points aft. Only the streamwise forward-flight term is retained.
    return 15*math.pi/32 * speed/(math.hypot(speed,normal)+abs(normal))


def peak_tip_speed(case,speed,induced,kx,flap,ky=0.,hinge=0.):
    """Peak relative speed over a revolution, including between azimuth samples."""
    tip = case.tip_speed
    mean = case.axial_m_s+induced
    if not kx and not ky and not any(flap):
        return math.hypot(tip+speed,mean)
    cone,b,c = flap
    sign = case.rotation
    # Tip-normal speed = mean + p cos + q sin + u cos² + v cos sin.
    flap_speed = sign*case.omega*(case.radius_m-hinge)
    p = induced*kx+flap_speed*c+speed*cone
    q = induced*ky-flap_speed*b
    u,v = speed*b,speed*c
    # t = tan(theta/2). Both components have denominator (1+t²)².
    normal = [mean+p+u,2*(q+v),2*(mean-u),2*(q-v),mean-p+u]
    tangent = [tip,2*sign*speed,2*tip,2*sign*speed,tip]
    squared = np.convolve(normal,normal)+np.convolve(tangent,tangent)
    # Differentiate squared(t)/(1+t²)^4. The degree-nine terms cancel.
    derivative = np.zeros(9)
    derivative[:-1] = np.arange(1,9)*squared[1:]
    derivative[1:] += np.arange(-8,0)*squared[:-1]
    # Including real parts of complex roots adds harmless sample points and
    # keeps nearly repeated real roots. Also check t at infinity (theta = pi).
    angles = np.r_[0.,math.pi/2,math.pi,-math.pi/2,2*np.arctan(np.roots(derivative[::-1]).real)]
    x,y = np.cos(angles),np.sin(angles)
    return float(np.hypot(tip+sign*speed*y,mean+p*x+q*y+u*x*x+v*x*y).max())


def harmonic_balance(evaluate,case,disk,theta,initial_vi,model):
    """Balance thrust and flap moments about an ideal articulated hinge."""
    scale = model["inertia_kg_m2"]*case.omega**2
    hinge = model["hinge_m"]
    restoring = hinge*(model["first_moment_kg_m"] or 0.)*case.omega**2
    basis = np.array([np.ones_like(theta),2*np.cos(theta),2*np.sin(theta)])
    radius = case.radius_m
    def residual(x):
        force, _, _, loads, *_ = evaluate(x[0]*case.tip_speed,x[1:])
        moments = loads["dT_N"] @ (disk.r-hinge) / case.blade_count
        harmonics = basis @ moments/len(theta)
        # At one per revolution only the offset part of centrifugal stiffness remains.
        harmonics -= restoring*x[1:]
        harmonics[0] -= scale*x[1]
        return np.r_[force*radius/case.blade_count,harmonics]

    x = np.array([initial_vi/case.tip_speed,0.,0.,0.])
    tolerance = 1e-10*max(1.e-4, np.linalg.norm(residual(x)))
    for iteration in range(15):
        f = residual(x)
        norm = float(np.linalg.norm(f))
        if norm<tolerance:
            if abs(x[1])+math.hypot(*x[2:])>math.radians(12):
                raise ValueError("Solved flap exceeds the 12 degree small-angle limit")
            return x[0]*case.tip_speed,x[1:],iteration,norm
        h = 1e-6
        jac = np.column_stack([(residual(x+d)-residual(x-d))/(2*h) for d in h*np.eye(4)])
        if not np.isfinite(jac).all() or np.linalg.cond(jac)>1e10:
            raise ValueError("Ill-conditioned flap and inflow balance")
        delta = np.linalg.solve(jac,-f)
        for backoff in range(12):
            trial = x+delta*2.**(-backoff)
            if 0<trial[0]<1 and np.linalg.norm(residual(trial))<norm:
                x = trial
                break
        else:
            break
    raise ValueError("Flap and inflow balance did not converge")
