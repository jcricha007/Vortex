"""Azimuthally averaged blade forces, evaluated on the projected velocity field."""
import numpy as np


class Disk:
    def __init__(self, case):
        self.case = case
        n = case.cells_per_radius
        span, chord, twist = np.asarray(case.sections).T
        edges = np.arange(n + 1) / n
        lo = np.maximum(edges[:-1], case.root)
        hi = edges[1:]
        self.active = np.flatnonzero(hi > lo)
        mid = (0.5 * (lo + hi))[self.active]
        self.r = mid * case.radius_m
        self.dr = (hi - lo)[self.active] * case.radius_m
        self.chord = np.interp(mid, span, chord)
        self.pitch = np.deg2rad(np.interp(mid, span, twist) + case.collective_deg)
        self.polar = None if case.polar is None else np.asarray(case.polar).T

    def loads(self, axial, swirl):
        """Input arrays correspond to active annuli. Return totals over all blades per ring."""
        c = self.case
        tangential = c.omega * self.r - swirl
        phi = np.arctan2(axial, tangential)
        alpha = self.pitch - phi
        a_deg = np.rad2deg(alpha)
        if self.polar is None:
            cl = np.clip(2 * np.pi * alpha, -1.2, 1.2)
            cd = 0.012 + 0.018 * cl**2
            limited = np.abs(2 * np.pi * alpha) > 1.2
        else:
            angles, lift, drag = self.polar
            cl = np.interp(a_deg, angles, lift)
            cd = np.interp(a_deg, angles, drag)
            limited = (a_deg < angles[0]) | (a_deg > angles[-1])
        speed_sq = tangential**2 + axial**2
        # Prandtl-type finite-blade taper on the distributed force. The zero
        # inflow limit is unity at every annulus midpoint inside the tip.
        f = c.blade_count * (c.radius_m - self.r) / (2 * self.r * np.maximum(abs(np.sin(phi)), 1e-9))
        tip = 2 / np.pi * np.arccos(np.exp(-f))
        scale = 0.5 * c.density_kg_m3 * speed_sq * c.blade_count * self.chord * self.dr * tip
        thrust = scale * (cl * np.cos(phi) - cd * np.sin(phi))
        torque = scale * (cl * np.sin(phi) + cd * np.cos(phi)) * self.r
        return {
            "r_over_R": self.r / c.radius_m, "dr_m": self.dr, "chord_m": self.chord,
            "pitch_deg": np.rad2deg(self.pitch), "alpha_deg": a_deg,
            "axial_m_s": axial, "swirl_m_s": swirl,
            "Re": self.chord * np.sqrt(speed_sq) / c.viscosity_m2_s,
            "mach": np.sqrt(speed_sq) / c.speed_of_sound_m_s,
            "Cl": cl, "Cd": cd, "tip_factor": tip, "polar_limited": limited,
            "dT_N": thrust, "dQ_Nm": torque, "dT_dr_N_m": thrust / self.dr,
        }
