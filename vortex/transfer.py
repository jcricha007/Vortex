"""Distribute steady point forces to a nearby set of free surface nodes in SI."""
import numpy as np


def in_frame(rows, origin, katana):
    points = np.array([[r[k] for k in ("x_m", "y_m", "z_m")] for r in rows], float)
    forces = np.array([[r[k] for k in ("Fx_N", "Fy_N", "Fz_N")] for r in rows], float)
    if katana:
        # Reflection as well as rotation. Compute moments *after* this transform.
        points = (points - origin)[:, [1, 0, 2]] * [-1, 1, -1]
        forces = forces[:, [1, 0, 2]] * [-1, 1, -1]
    return points, forces


def balance(points, forces, nodes, applied, *, expected=None):
    """Check all six resultants about the target frame origin, including near zero."""
    def wrench(x, f):
        return np.r_[f.sum(axis=0), np.cross(x, f).sum(axis=0)]

    source = wrench(points, forces) if expected is None else np.asarray(expected)
    target = wrench(nodes, applied)
    error = np.abs(target - source)
    scale = np.linalg.norm(forces, axis=1).sum()
    length = np.max(np.linalg.norm(points, axis=1))
    if (not np.isfinite(error).all() or error[:3].max() > 1e-9 * max(1., scale)
            or error[3:].max() > 1e-9 * max(1., scale * length)):
        raise ValueError("Transferred forces or moments do not close")
    return dict(source_force_N=source[:3].tolist(), source_moment_Nm=source[3:].tolist(),
                applied_force_N=target[:3].tolist(), applied_moment_Nm=target[3:].tolist(),
                max_force_error_N=float(error[:3].max()), max_moment_error_Nm=float(error[3:].max()))


def _patch(offsets, distances, force):
    """Minimum weighted norm nodal forces subject to sum(f)=F and sum(r cross f)=0."""
    length = distances.max()
    if length <= 0:
        raise ValueError("Coincident target nodes")
    x, y, z = (offsets / length).T
    a = np.zeros((6, len(x), 3))
    a[:3] = np.eye(3)[:, None, :]
    a[3, :, 1], a[3, :, 2] = -z, y
    a[4, :, 0], a[4, :, 2] = z, -x
    a[5, :, 0], a[5, :, 1] = -y, x
    a = a.reshape(6, -1)
    weights = 1 / (1 + (2 * distances / length)**2)
    weighted = a.T * np.repeat(weights, 3)[:, None]
    gram = a @ weighted
    if np.linalg.cond(gram) > 1e8:
        raise ValueError("Ill-conditioned target patch. Select non-collinear surface nodes.")
    vector = np.r_[force, 0., 0., 0.]
    return (weighted @ np.linalg.solve(gram, vector)).reshape(-1, 3)


def distribute(points, forces, nodes, eligible, max_distance):
    """Map integrated loads, rejecting missing surfaces and excessive extrapolation."""
    points, forces, nodes = (np.asarray(a, float) for a in (points, forces, nodes))
    if (points.shape != forces.shape or not len(points)
            or any(a.ndim != 2 or a.shape[1] != 3 or not np.isfinite(a).all()
                   for a in (points, forces, nodes))):
        raise ValueError("Expected finite XYZ positions and forces")
    if not np.isfinite(max_distance) or max_distance <= 0:
        raise ValueError("Use a positive, finite maximum distance in metres")
    ids = np.array(sorted(set(eligible)), dtype=int)
    if len(ids) < 3 or ids[0] < 0 or ids[-1] >= len(nodes):
        raise ValueError("Select at least three free surface nodes")
    candidates = nodes[ids]
    applied = np.zeros_like(nodes)
    patches = []
    for i, (p, f) in enumerate(zip(points, forces, strict=True), 1):
        d = np.linalg.norm(candidates - p, axis=1)
        nearby = np.flatnonzero(d <= max_distance)
        if len(nearby) < 3:
            raise ValueError(f"Strip {i} lacks three free surface nodes within {max_distance:g} m. "
                             f"Nearest is {d.min():.6g} m. Check blade, units, region and pose.")
        chosen = nearby[np.argsort(d[nearby], kind="stable")[:128]]
        target = ids[chosen]
        patch = _patch(nodes[target] - p, d[chosen], f)
        magnitude = np.linalg.norm(f)
        ratio = np.linalg.norm(patch, axis=1).sum() / magnitude if magnitude else 0.
        if ratio > 3:
            raise ValueError(f"Strip {i} requires excessive force amplification. Check geometry and region.")
        check = balance(p[None], f[None], nodes[target], patch)
        patches.append(dict(nodes=len(target), nearest_m=float(d[chosen[0]]),
                            farthest_m=float(d[chosen[-1]]), amplification=float(ratio),
                            max_force_error_N=check["max_force_error_N"],
                            max_moment_error_Nm=check["max_moment_error_Nm"]))
        applied[target] += patch
    balance(points, forces, nodes, applied)
    return applied, patches
