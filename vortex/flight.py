"""Rigid rotor in uniform forward inflow, with optional ground proximity."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from .case import Case, number
from .disk import Disk
from .output import csv_text


def _point(case, speed, height, samples):
    disk = Disk(case)
    area = math.pi * case.radius_m**2
    phase = 2*math.pi*np.arange(samples)/samples
    theta = np.radians(case.phase_deg) + case.rotation*phase
    # Free stream along +X. Tangential projection onto the positive azimuth
    # basis is -V sin(theta). Disk.loads expects the projection along rotation.
    swirl = -case.rotation*speed*np.sin(theta)[:, None]
    axial = case.axial_m_s
    def evaluate(vi):
        # Equivalent free-air inflow vi. Ground reduces induced power at equal
        # thrust. Apply the ratio to induced velocity, never to profile drag.
        fraction = 1.
        if height is not None and (vi or not speed):
            fraction -= (1/(4*height))**2 * (vi**2/(vi**2+speed**2) if speed else 1.)
        induced = vi*fraction
        loads = disk.loads(axial + induced, swirl)
        thrust = float(loads["dT_N"].sum(axis=1).mean())
        momentum = 2*case.density_kg_m3*area*vi*math.hypot(speed, axial+vi)
        return thrust-momentum, induced, fraction, loads

    lo, hi = 0., case.tip_speed
    if evaluate(lo)[0] <= 0 or evaluate(hi)[0] >= 0:
        raise ValueError("No positive powered uniform-inflow solution at these settings")
    for _ in range(48):
        vi = (lo+hi)/2
        residual, induced, fraction, loads = evaluate(vi)
        if residual > 0:
            lo = vi
        else:
            hi = vi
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
    mach = math.hypot(speed+case.tip_speed, axial+induced)/case.speed_of_sound_m_s
    if mach > .65:
        raise ValueError("Advancing tip Mach exceeds 0.65")
    warnings = []
    if loads["polar_limited"].any():
        warnings.append("Section data or lift cap reached at one or more azimuths.")
    if ((loads["polar_confidence"] >= 0) & (loads["polar_confidence"] < .8)).any():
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
                   induced_m_s=induced, induced_power_W=total*induced, ground_factor=fraction,
                   advance_ratio=speed/case.tip_speed, momentum_residual_N=residual,
                   advancing_tip_mach=mach, min_Re=float(loads["Re"].min()),
                   Mx_Nm=float(-case.blade_count*np.mean(radial_thrust*np.sin(theta))),
                   My_Nm=float(case.blade_count*np.mean(radial_thrust*np.cos(theta))),
                   blade_thrust_range_N=float(np.ptp(blade_t)),
                   limited_samples=int(loads["polar_limited"].any(axis=1).sum()))
    rows = [dict(time_s=float(phase[i]/case.omega), azimuth_deg=float(np.degrees(theta[i])%360),
                 thrust_N=float(blade_t[i]), torque_Nm=float(blade_q[i]),
                 root_flap_Nm=float(flap[i]), root_edge_Nm=float(edge[i]),
                 min_alpha_deg=float(loads["alpha_deg"][i].min()),
                 max_alpha_deg=float(loads["alpha_deg"][i].max()),
                 limited=bool(loads["polar_limited"][i].any())) for i in range(samples)]
    return summary, rows, warnings


def analyze(case, speed_m_s=0., height_R=None, samples=72):
    if len(case.stages()) != 1:
        raise ValueError("Use a single rotor for uniform inflow analysis")
    speed = number(speed_m_s, "In-plane airspeed")
    if speed < 0 or speed >= case.tip_speed*case.root:
        raise ValueError(f"Use 0 to below {case.tip_speed*case.root:.5g} m/s to avoid retreating root reverse flow")
    if type(samples) is not int or not 24 <= samples <= 720 or samples % 4:
        raise ValueError("Choose 24 to 720 samples per turn in increments of four")
    if height_R is not None:
        height_R = number(height_R, "Ground clearance in radii")
        if height_R < .5 or case.axial_m_s != 0:
            raise ValueError("Ground screening requires at least 0.5 R clearance and zero axial speed")
    summary, rows, warnings = _point(case, speed, height_R, samples)
    baseline, _, reference_warnings = _point(case, 0., None, samples)
    return dict(schema="vortex.flight/1", case=case.data(), speed_m_s=speed, height_R=height_R,
                samples=samples, summary=summary, free_air_axial=baseline, azimuth=rows,
                warnings=warnings, reference_warnings=reference_warnings,
                model="Uniform momentum inflow, rigid blades, optional Cheeseman-Bennett ground effect",
                convention="Air along +X. Thrust and torque on air. Root and hub moments on rotor.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("--speed", type=float, default=0., help="in-plane airspeed, m/s")
    p.add_argument("--height-R", type=float, help="shaft height above ground in rotor radii")
    p.add_argument("--samples", type=int, default=72)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        report = analyze(Case.read(args.case), args.speed, args.height_R, args.samples)
        args.out.mkdir(parents=True)
        (args.out/"flight.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        (args.out/"azimuth.csv").write_text(csv_text(report["azimuth"]), encoding="utf-8", newline="")
        print(json.dumps(report["summary"]))
        for warning in report["warnings"]:
            print(warning)
    except (OSError, ValueError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
