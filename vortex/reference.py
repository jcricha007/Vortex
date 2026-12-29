"""Independent annular momentum balance for positive powered axial flow."""
import numpy as np

from .disk import Disk


def bemt(case):
    d = Disk(case)
    tip = case.omega * d.r
    ratio = case.axial_m_s / tip
    sigma = case.blade_count * d.chord / (2*np.pi*d.r)
    speed = np.hypot(tip, case.axial_m_s)
    span = d.r / case.radius_m

    def balance(phi):
        sn, cs = np.sin(phi), np.cos(phi)
        cl, cd, limited, _ = d.sections.evaluate(span, d.chord, speed, d.pitch-phi)
        cn, ct = cl*cs - cd*sn, cl*sn + cd*cs
        F = 2/np.pi * np.arccos(np.exp(-case.blade_count*(1-span)/(2*span*sn)))
        # Eliminate the induced axial and tangential speeds from the two
        # annular momentum balances. This form has a regular hover limit.
        residual = 4*F*sn*(sn - ratio*cs) - sigma*(cn + ratio*ct)
        w = tip / np.maximum(1e-9, cs + sigma*ct/(4*F*sn))
        return residual, w, cn, ct, limited

    for _ in range(8):
        lo = np.maximum(np.arctan(ratio), 1e-7)
        hi = np.full_like(lo, np.pi/2 - 1e-6)
        bracket = (balance(lo)[0] <= 0) & (balance(hi)[0] >= 0)
        for _ in range(40):
            mid = (lo+hi)/2
            pos = balance(mid)[0] > 0
            lo, hi = np.where(pos, lo, mid), np.where(pos, mid, hi)
        residual, updated, cn, ct, limited = balance(mid)
        error = abs(updated - speed) / tip
        speed = updated
        if not case.polar_grid or error.max() < 1e-7:
            break
    valid = bracket & (np.abs(residual) < 1e-6) & (cn >= 0) & (ct >= 0)
    if case.polar_grid:
        valid &= error < 1e-5
    scale = 0.5 * case.density_kg_m3 * speed**2 * case.blade_count * d.chord
    thrust, torque = cn * scale * d.dr, ct * scale * d.dr * d.r
    def masked(values):
        return [float(v) if ok else None for v, ok in zip(values, valid)]
    return {
        "method": "Annular BEMT with swirl and Prandtl tip loss",
        "valid": bool(valid.all()), "polar_limited": bool(limited.any()),
        "thrust_N": float(thrust.sum()) if valid.all() else None,
        "torque_Nm": float(torque.sum()) if valid.all() else None,
        "r_over_R": span.tolist(), "dT_dr_N_m": masked(cn * scale),
        "dQ_dr_Nm_m": masked(ct * scale * d.r), "flow_angle_deg": masked(np.rad2deg(mid)),
    }
