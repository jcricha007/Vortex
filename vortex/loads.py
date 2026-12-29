"""Conservative steady aerodynamic reactions on straight radial blade reference lines."""
from math import cos, fsum, isclose, radians, sin


def _check(actual, expected, name):
    if not isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-9):
        raise ValueError(f"Blade loads do not reproduce {name}")


def _sections(radius, stage):
    """Outboard loads reduced to each cut. The last cut is a free tip."""
    rings, count = stage["rings"], stage["blade_count"]
    strips = []
    inner = stage["root"] * radius
    for fraction, width, thrust, torque in zip(
            *(rings[k] for k in ("r_over_R", "dr_m", "dT_N", "dQ_Nm")), strict=True):
        r = fraction * radius
        _check(r - width / 2, inner, "strip inner radius")
        if width <= 0 or r <= 0:
            raise ValueError("Expected positive strip widths and radii")
        # dQ is already signed about +Z. Do not apply rotation a second time.
        strips.append((r, width, -thrust / count, -torque / (count * r)))
        inner = r + width / 2
    _check(inner, radius, "tip radius")
    cuts = []
    axial = tangent = first_axial = first_tangent = 0.
    for r, width, fz, ft in [(radius, 0., 0., 0.), *reversed(strips)]:
        cut = r - width / 2
        axial += fz
        tangent += ft
        first_axial += r * fz
        first_tangent += r * ft
        cuts.append(dict(r_m=cut, r_over_R=cut/radius, axial_N=axial, tangent_N=tangent,
                         flap_Nm=cut*axial-first_axial, edge_Nm=first_tangent-cut*tangent))
    return strips, cuts[::-1]


def blade_loads(result):
    """Return a compact report, per-strip point loads and equivalent root wrenches."""
    if not result["summary"]["converged"]:
        raise ValueError("Blade loads require converged steady loads")
    radius = result["case"]["radius_m"]
    stages, forces, roots = [], [], []
    for i, stage in enumerate(result["stages"], 1):
        strips, cuts = _sections(radius, stage)
        root = cuts[0]
        count = stage["blade_count"]
        ox, oy, oz = stage["origin_m"]
        thrust = -count * root["axial_N"]
        torque = -count * (root["edge_Nm"] + root["r_m"] * root["tangent_N"])
        _check(thrust, stage["summary"]["thrust_N"], "stage thrust")
        _check(torque, stage["summary"]["torque_Nm"], "stage torque")
        stages.append(dict(stage=i, blade_count=count, thrust_N=thrust, torque_Nm=torque,
                           origin_m=stage["origin_m"], cuts=cuts))
        for blade in range(count):
            azimuth = (stage["phase_deg"] + 360 * blade / count) % 360
            a = radians(azimuth)
            c, s = cos(a), sin(a)

            def vector(r, fz, ft):
                return dict(stage=i, blade=blade+1, azimuth_deg=azimuth, r_m=r,
                            x_m=ox+c*r, y_m=oy+s*r, z_m=oz,
                            Fx_N=-s*ft, Fy_N=c*ft, Fz_N=fz)

            for r, width, fz, ft in strips:
                forces.append(dict(**vector(r, fz, ft), dr_m=width,
                                   axial_N_m=fz/width, tangent_N_m=ft/width))
            roots.append(dict(**vector(root["r_m"], root["axial_N"], root["tangent_N"]),
                              Mx_Nm=-s*root["flap_Nm"], My_Nm=c*root["flap_Nm"],
                              Mz_Nm=root["edge_Nm"]))
    _check(-fsum(f["Fz_N"] for f in forces), result["summary"]["thrust_N"], "total thrust")
    _check(-fsum(f["x_m"]*f["Fy_N"]-f["y_m"]*f["Fx_N"] for f in forces),
           result["summary"]["torque_Nm"], "total torque")
    report = dict(schema="vortex.blade-loads/1", model="steady disk, equal load per blade",
                  convention="Air on blade. +Z downstream, +theta about +Z. SI units.",
                  reference="Radial reference lines at initial phase. Moments use the listed cut or root.",
                  omitted=["mass and inertia", "pitching moments", "sweep and coning", "wake fluctuations"],
                  warnings=result["warnings"], stages=stages)
    return report, forces, roots
