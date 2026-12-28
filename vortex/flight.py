"""Single rotor with optional inflow gradient, blade flapping and ground proximity."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from .case import Case, number
from .disk import Disk
from .output import csv_text
from . import motion


def _point(case, speed, height, samples, cos_deg=0., sin_deg=0., model=None):
    model = motion.settings(model)
    disk = Disk(case)
    area = math.pi * case.radius_m**2
    phase = 2*math.pi*np.arange(samples)/samples
    theta = np.radians(case.phase_deg) + case.rotation*phase
    cyclic = cos_deg*np.cos(theta) + sin_deg*np.sin(theta)
    offset = np.deg2rad(cyclic)[:, None]
    # Free stream along +X. Tangential projection onto the positive azimuth
    # basis is -V sin(theta). Disk.loads expects the projection along rotation.
    swirl = -case.rotation*speed*np.sin(theta)[:, None]
    axial = case.axial_m_s
    cosine,sine = np.cos(theta),np.sin(theta)
    fixed = np.deg2rad(model["flap_deg"] or [0.,0.,0.])
    hinge = model["hinge_m"]
    if hinge>case.root*case.radius_m:
        raise ValueError("The flap hinge must be at or inside the active blade root")
    if model["first_moment_kg_m"] and model["inertia_kg_m2"]>model["first_moment_kg_m"]*(case.radius_m-hinge):
        raise ValueError("Blade inertia and first moment imply mass beyond the tip")
    gx,ky = model["gradient_xy"] or (0.,0.)
    def evaluate(vi,terms=fixed):
        # Equivalent free-air inflow vi. Ground reduces induced power at equal
        # thrust. Apply the ratio to induced velocity, never to profile drag.
        fraction = 1.
        if height is not None and (vi or not speed):
            fraction -= (1/(4*height))**2 * (vi**2/(vi**2+speed**2) if speed else 1.)
        induced = vi*fraction
        kx = motion.gradient(speed,axial+induced) if model["inflow"]=="linear" else gx
        beta = terms[0]+terms[1]*cosine+terms[2]*sine
        rate = case.rotation*case.omega*(terms[2]*cosine-terms[1]*sine)
        induced_field = induced*(1+(kx*cosine+ky*sine)[:,None]*disk.r/case.radius_m)
        normal = axial+induced_field+rate[:,None]*(disk.r-hinge)+(speed*cosine*beta)[:,None]
        loads = disk.loads(normal,swirl,offset)
        thrust = float(loads["dT_N"].sum(axis=1).mean())
        momentum = 2*case.density_kg_m3*area*vi*math.hypot(speed, axial+vi)
        return thrust-momentum, induced, fraction, loads, kx, beta, rate, induced_field

    lo, hi = 0., case.tip_speed
    if evaluate(lo)[0] <= 0 or evaluate(hi)[0] >= 0:
        raise ValueError("No positive powered inflow solution at these settings")
    for _ in range(48):
        vi = (lo+hi)/2
        residual = evaluate(vi)[0]
        if residual > 0:
            lo = vi
        else:
            hi = vi
    iterations, balance = 0,None
    if model["inertia_kg_m2"] is not None:
        vi,fixed,iterations,balance = motion.harmonic_balance(
            evaluate,case,disk,theta,vi,model)
    residual,induced,fraction,loads,kx,beta,rate,induced_field = evaluate(vi,fixed)
    t = loads["dT_N"]/case.blade_count
    q = case.rotation*loads["dQ_Nm"]/case.blade_count
    arm = disk.r - case.root*case.radius_m
    radial_thrust = t @ disk.r
    blade_t = t.sum(axis=1)
    blade_q = q.sum(axis=1)
    flap = t @ arm
    edge = -(q/disk.r) @ arm
    total = float(blade_t.mean()*case.blade_count)
    torque = float(blade_q.mean()*case.blade_count)
    power = torque*case.rotation*case.omega
    if not all(map(math.isfinite, (total, power, residual))) or total <= 0 or power <= 0 or abs(residual) > 1e-8*max(total, 1.):
        raise ValueError("Powered blade loads and momentum did not converge")
    tip_induced = induced*(1+kx*cosine+ky*sine)
    amplitude = math.hypot(kx,ky)
    mach = motion.peak_tip_speed(case,speed,induced,kx,fixed,ky,hinge)/case.speed_of_sound_m_s
    if mach > .65:
        raise ValueError("Advancing tip Mach exceeds 0.65")
    warnings = []
    if amplitude>1:
        warnings.append("Linear inflow predicts a local upwash region.")
    if model["inertia_kg_m2"] is not None or model["flap_deg"] is not None:
        warnings.append("Flapping loads and moments are aerodynamic only. Hinge reactions are excluded.")
    if loads["polar_limited"].any():
        warnings.append("Section data or lift cap reached at one or more azimuths.")
    confidence = loads["polar_confidence"]
    uncertain = ((confidence >= 0) & (confidence < .8)).any(axis=1)
    if uncertain.any():
        warnings.append("Low confidence in one or more section coefficients.")
    if mach > .3:
        warnings.append("Advancing tip Mach exceeds 0.3. Compressibility is omitted.")
    if loads["Re"].min() < 1e5:
        warnings.append("Some sections are below Re 100,000.")
    if not case.polar and not case.polar_grid:
        warnings.append("Generic airfoil coefficients.")
    if case.polar_grid and case.polar_grid["source"].startswith("Thin airfoil"):
        warnings.append("Thin-airfoil screening coefficients. No stall model.")
    summary = dict(thrust_N=total, torque_Nm=torque, shaft_power_W=power,
                   induced_m_s=induced, induced_power_W=float(np.sum(loads["dT_N"]*induced_field)/samples),
                   ground_factor=fraction, inflow_gradient=kx,flap_deg=np.rad2deg(fixed).tolist(),
                   balance_iterations=iterations, balance_residual_Nm=balance,
                   lateral_gradient=ky,hinge_m=hinge,
                   tip_induced_min_m_s=induced*(1-amplitude),tip_induced_max_m_s=induced*(1+amplitude),
                   advance_ratio=speed/case.tip_speed, momentum_residual_N=residual,
                   advancing_tip_mach=mach, min_Re=float(loads["Re"].min()),
                   Mx_Nm=float(-case.blade_count*np.mean(radial_thrust*np.sin(theta))),
                   My_Nm=float(case.blade_count*np.mean(radial_thrust*np.cos(theta))),
                   blade_thrust_range_N=float(np.ptp(blade_t)),
                   low_confidence_samples=int(uncertain.sum()),
                   limited_samples=int(loads["polar_limited"].any(axis=1).sum()))
    rows = [dict(time_s=float(phase[i]/case.omega), azimuth_deg=float(np.degrees(theta[i])%360),
                 flap_deg=float(np.degrees(beta[i])),flap_rate_rad_s=float(rate[i]),
                 tip_induced_m_s=float(tip_induced[i]),
                 hinge_flap_Nm=float(radial_thrust[i]-hinge*blade_t[i]),
                 cyclic_deg=float(cyclic[i]), pitch_offset_deg=float(case.collective_deg+cyclic[i]),
                 thrust_N=float(blade_t[i]), torque_Nm=float(blade_q[i]),
                 root_flap_Nm=float(flap[i]), root_edge_Nm=float(edge[i]),
                 min_alpha_deg=float(loads["alpha_deg"][i].min()),
                 max_alpha_deg=float(loads["alpha_deg"][i].max()),
                 limited=bool(loads["polar_limited"][i].any())) for i in range(samples)]
    return summary, rows, warnings


def _cyclic_limit(case):
    # Continuous extrema occur at active section endpoints, including the cutout.
    span, _, twist = np.array(case.sections).T
    pitch = case.collective_deg + np.r_[np.interp(case.root, span, twist), twist[span > case.root]]
    return max(0., float(min(pitch.min(), 60-pitch.max())))


def _balance(evaluate, start, limit, radius):
    """Damped Newton solve for the two time-averaged bending moments at fixed collective."""
    def moments(point):
        return np.array([point[0]["Mx_Nm"], point[0]["My_Nm"]])

    history = []
    controls = start
    point = evaluate(*controls)
    for _ in range(12):
        result = point[0]
        residual = moments(point)
        norm = math.hypot(*residual)
        tolerance = max(1e-10, 1e-8*result["thrust_N"]*radius)
        history.append(dict(cos_deg=float(controls[0]), sin_deg=float(controls[1]),
                            Mx_Nm=result["Mx_Nm"], My_Nm=result["My_Nm"],
                            thrust_N=result["thrust_N"], tolerance_Nm=tolerance))
        if norm <= tolerance:
            if result["limited_samples"] or result["low_confidence_samples"]:
                raise ValueError("Cyclic trim requires section data within limits and adequate confidence")
            return controls, point, history
        if limit < 1e-7:
            raise ValueError("No cyclic authority within the active pitch limits")
        # Keep both sides of the derivative stencil inside the allowed amplitude.
        h = min(.001, limit/4)
        center = controls * min(1., (limit-h)/max(h, math.hypot(*controls)))
        jac = np.column_stack([(moments(evaluate(*(center+d)))-moments(evaluate(*(center-d))))/(2*h)
                               for d in np.eye(2)*h])
        if not np.isfinite(jac).all() or np.linalg.cond(jac) > 1e8:
            raise ValueError("Insufficient independent cyclic authority for hub trim")
        delta = np.linalg.solve(jac, -residual)
        for step in range(12):
            trial = controls + delta*(.5**step)
            if math.hypot(*trial) > limit:
                continue
            try:
                proposal = evaluate(*trial)
            except ValueError:
                continue
            if math.hypot(*moments(proposal)) < norm:
                controls, point = trial, proposal
                break
        else:
            break
    raise ValueError("Cyclic trim did not balance the hub moments within the pitch and inflow limits")


def analyze(case, speed_m_s=0., height_R=None, samples=72, *, cos_deg=0., sin_deg=0., trim=False,model=None):
    model = motion.settings(model)
    if trim and model["inertia_kg_m2"] is not None:
        raise ValueError("Disable hub trim when solving articulated blade motion.")
    if len(case.stages()) != 1:
        raise ValueError("Use a single rotor for forward flight analysis")
    speed = number(speed_m_s, "In-plane airspeed")
    if speed < 0 or speed >= case.tip_speed*case.root:
        raise ValueError(f"Use 0 to below {case.tip_speed*case.root:.5g} m/s to avoid retreating root reverse flow")
    if type(samples) is not int or not 24 <= samples <= 720 or samples % 4:
        raise ValueError("Choose 24 to 720 samples per turn in increments of four")
    if height_R is not None:
        height_R = number(height_R, "Ground clearance in radii")
        if height_R < .5 or case.axial_m_s != 0:
            raise ValueError("Ground screening requires at least 0.5 R clearance and zero axial speed")
    if type(trim) is not bool:
        raise ValueError("Cyclic trim must be a boolean")
    controls = np.array([number(cos_deg, "Cosine cyclic"), number(sin_deg, "Sine cyclic")])
    limit = _cyclic_limit(case)
    if math.hypot(*controls) > limit:
        raise ValueError(f"Keep cyclic amplitude at or below {limit:.5g} degrees for 0-60 degree section pitch")
    def evaluate(a, b):
        return _point(case, speed, height_R, samples, a, b,model)

    history = []
    comparison = None
    if trim:
        controls, point, history = _balance(evaluate, controls, limit, case.radius_m)
    else:
        point = evaluate(*controls)
    summary, rows, warnings = point
    if math.hypot(*controls) or trim:
        comparison, _, _ = evaluate(0., 0.)
        if comparison["limited_samples"] or comparison["low_confidence_samples"]:
            warnings.append("Zero cyclic comparison has section limits or low confidence.")
    baseline, _, reference_warnings = _point(case, 0., None, samples)
    return dict(schema="vortex.flight/1", case=case.data(), speed_m_s=speed, height_R=height_R,
                controls=dict(cos_deg=float(controls[0]), sin_deg=float(controls[1]),
                              amplitude_deg=math.hypot(*controls), limit_deg=limit, trimmed=trim),
                trim_history=history, zero_cyclic=comparison,
                samples=samples, summary=summary, free_air_axial=baseline, azimuth=rows,
                warnings=warnings, reference_warnings=reference_warnings,
                motion=model,model=model["inflow"]+" inflow with optional first-harmonic motion",
                convention="Air along +X. Thrust and torque on air. Root and hub moments on rotor.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("--speed", type=float, default=0., help="in-plane airspeed, m/s")
    p.add_argument("--height-R", type=float, help="shaft height above ground in rotor radii")
    p.add_argument("--samples", type=int, default=72)
    p.add_argument("--cos-deg", type=float, default=0., help="cosine cyclic pitch in degrees")
    p.add_argument("--sin-deg", type=float, default=0., help="sine cyclic pitch in degrees")
    p.add_argument("--trim", action="store_true", help="balance Mx and My at fixed collective")
    motion.arguments(p)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        report = analyze(Case.read(args.case), args.speed, args.height_R, args.samples,
                         cos_deg=args.cos_deg, sin_deg=args.sin_deg, trim=args.trim,model=motion.options(args))
        args.out.mkdir(parents=True)
        (args.out/"flight.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        (args.out/"azimuth.csv").write_text(csv_text(report["azimuth"]), encoding="utf-8", newline="")
        print(json.dumps(report["summary"]))
        print(json.dumps(report["controls"]))
        for warning in report["warnings"]:
            print(warning)
    except (OSError, ValueError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
