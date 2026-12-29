"""Identify section data limits and the forces affected in a converged disk solution."""
from collections import Counter
import math

import numpy as np

AXES = ("r_over_R", "Re", "mach", "alpha_deg")


def _bounds(rotor):
    if rotor.polar_grid:
        a = np.asarray(rotor.polar_grid["rows"], float)
        return rotor.polar_grid["source"], {
            key: [float(a[:,i].min()), float(a[:,i].max())] for i, key in enumerate(AXES)
            if np.ptp(a[:,i]) > 0}
    if rotor.polar:
        return "Single section polar", {"alpha_deg": [rotor.polar[0][0], rotor.polar[-1][0]]}
    return ("Generic with spanwise zero lift" if rotor.zero_lift_deg else "Generic lift and drag"), {}


def _share(values, flags):
    absolute = np.abs(values)
    total = float(absolute.sum())
    return float(absolute[flags].sum())/total if total else None


def exposure(ring):
    """Partition low-Re contributions by absolute load, even on a constant polar."""
    re = np.asarray(ring["Re"])
    groups = {}
    for limit in (10000, 50000, 100000):
        mask = re < limit
        groups[str(limit)] = dict(strips=int(mask.sum()), thrust_share=_share(ring["dT_N"],mask),
                                 torque_share=_share(ring["dQ_Nm"],mask))
    return groups


def assess(case, stages, converged):
    """Report the actual queries. A constant interpolation axis is not evidence of coverage."""
    reports, strips = [], []
    for i, ((rotor, _), stage) in enumerate(zip(case.stages(), stages, strict=True), 1):
        ring = stage["rings"]
        model, bounds = _bounds(rotor)
        observed = {key: [min(ring[key]), max(ring[key])] for key in AXES}
        counts = Counter()
        flags = []
        for j, capped in enumerate(ring["polar_limited"]):
            point = {key: ring[key][j] for key in AXES}
            issues = []
            for key, (lo, hi) in bounds.items():
                value = point[key]
                if value < lo or value > hi:
                    issues.append(key+("_low" if value < lo else "_high"))
            if capped and not issues:
                issues.append("lift_cap" if not bounds else "lookup_limit")
            confidence = ring["polar_confidence"][j]
            if 0 <= confidence < .8:
                issues.append("low_confidence")
            counts.update(issues)
            flags.append(bool(issues))
            strips.append(dict(stage=i, **point, dT_N=ring["dT_N"][j], dQ_Nm=ring["dQ_Nm"][j],
                               confidence=confidence if confidence >= 0 else None,
                               limited=bool(capped), review=bool(issues), issues=" | ".join(issues)))
        flags = np.asarray(flags)
        lo, hi = observed["Re"]
        # Round outward for an acquisition plan. Do not clip to an estimator's range.
        levels = sorted(set(int(round(x)) for x in np.geomspace(max(1, math.floor(.9*lo)),
                                                                max(2, math.ceil(1.1*hi)), 6)))
        request = dict(reynolds=levels, alpha_deg=[math.floor(observed["alpha_deg"][0]-1),
                                                 math.ceil(observed["alpha_deg"][1]+1)],
                       mach=[0, math.ceil(observed["mach"][1]*110)/100],
                       span=observed["r_over_R"])
        reports.append(dict(stage=i, model=model, bounds=bounds, observed=observed,
                            constant_axes=[k for k in AXES if k not in bounds and k != "alpha_deg"],
                            sections=len(flags), flagged=int(flags.sum()), reasons=dict(counts),
                            below_Re_100000=sum(x < 100000 for x in ring["Re"]),below_Re=exposure(ring),
                            thrust_share=_share(ring["dT_N"], flags), torque_share=_share(ring["dQ_Nm"], flags),
                            requested_grid=request))
    return dict(schema="vortex.coverage/1", converged=bool(converged), stages=reports, strips=strips,
                scope="Steady disk samples. Shares use absolute strip loads. A grid request is not a polar.")
