"""Azimuthally averaged blade forces, evaluated on the projected velocity field."""
import numpy as np

from .polars import Sections, StripLookup


def tip_edges(span,n,count):
    """Keep every flow-cell face. Split the outer tenth at the authored stations."""
    base = np.arange(n+1)/n
    cuts = np.unique(np.r_[base,.9,span[span>.9]])
    # A station may coincide to roundoff with a face. Keep the exact face.
    cuts = [x for x in cuts if x in base or np.min(abs(base-x))>1.e-12]
    out = [0.]
    for a,b in zip(cuts,cuts[1:]):
        if b-a<1.e-12:
            raise ValueError("Tip stations are too close to resolve")
        out.extend(np.linspace(a,b,count+1)[1:] if a>=.9-1.e-12 else [b])
        if len(out)>257:
            raise ValueError("Reduce tip subdivisions to stay below 257 strips")
    return np.array(out)


class Disk:
    def __init__(self, case):
        self.case = case
        n = case.cells_per_radius
        span, chord, twist = np.asarray(case.sections).T
        edges = np.arange(n + 1) / n
        if case.tip_subdivisions>1:
            edges = tip_edges(span,n,case.tip_subdivisions)
        lo = np.maximum(edges[:-1], case.root)
        hi = edges[1:]
        self.active = np.flatnonzero(hi > lo)
        mid = (0.5 * (lo + hi))[self.active]
        self.r = mid * case.radius_m
        self.dr = (hi - lo)[self.active] * case.radius_m
        if case.tip_subdivisions>1:
            # Several blade strips can occupy the same finite-volume annulus.
            self.active = np.floor(mid*n).astype(int).clip(0,n-1)
            self.parents,self.starts = np.unique(self.active,return_index=True)
        else:
            self.parents = self.active
            self.starts = None
        self.chord = np.interp(mid, span, chord)
        self.pitch = np.deg2rad(np.interp(mid, span, twist) + case.collective_deg)
        self.sections = Sections(case)
        grid = self.sections.grid
        self.lookup = None
        # Avoid expanding large span-dependent tables for very fine grids.
        if grid and len(grid.axes[2]) == 1 and (
                len(grid.axes[0]) == 1 or len(mid)*grid.values[0].nbytes <= 4*1024**2):
            self.lookup = StripLookup(grid, self.r / case.radius_m)

    def integrate(self,loads):
        """Sum integrated strip forces and shaft moments once per parent cell."""
        if self.starts is None:
            return loads["dT_N"],loads["dQ_Nm"]
        return tuple(np.add.reduceat(loads[k],self.starts) for k in ("dT_N","dQ_Nm"))

    def loads(self, axial, swirl, pitch_offset=0.):
        """Active annuli, optional azimuth pitch offset in radians. Totals over all blades per ring."""
        c = self.case
        tangential = c.omega * self.r - swirl
        phi = np.arctan2(axial, tangential)
        pitch = self.pitch + pitch_offset
        alpha = pitch - phi
        a_deg = np.rad2deg(alpha)
        speed_sq = tangential**2 + axial**2
        speed = np.sqrt(speed_sq)
        reynolds = self.chord * speed / c.viscosity_m2_s
        if self.lookup is None:
            cl, cd, limited, confidence = self.sections.evaluate(
                self.r / c.radius_m, self.chord, speed, alpha)
        else:
            cl, cd, limited, confidence = self.lookup.evaluate(reynolds, a_deg)
        # Prandtl-type finite-blade taper on the distributed force. The zero
        # inflow limit is unity at every annulus midpoint inside the tip.
        f = c.blade_count * (c.radius_m - self.r) / (2 * self.r * np.maximum(abs(np.sin(phi)), 1e-9))
        tip = 2 / np.pi * np.arccos(np.exp(-f))
        scale = 0.5 * c.density_kg_m3 * speed_sq * c.blade_count * self.chord * self.dr * tip
        thrust = scale * (cl * np.cos(phi) - cd * np.sin(phi))
        torque = scale * (cl * np.sin(phi) + cd * np.cos(phi)) * self.r
        return {
            "r_over_R": self.r / c.radius_m, "dr_m": self.dr, "chord_m": self.chord,
            "pitch_deg": np.rad2deg(pitch), "alpha_deg": a_deg,
            "axial_m_s": axial, "swirl_m_s": swirl,
            "Re": reynolds, "mach": speed / c.speed_of_sound_m_s,
            "Cl": cl, "Cd": cd, "tip_factor": tip, "polar_limited": limited,
            "polar_confidence": confidence,
            "dT_N": thrust, "dQ_Nm": torque, "dT_dr_N_m": thrust / self.dr,
        }
