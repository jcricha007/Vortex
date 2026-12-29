"""Oriented rotor skin in metres, shaft along Z, downstream positive."""
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np


def rotate(points, angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.asarray(points) @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def symmetric_section(samples=96):
    """Unit-chord closed 12% section, trailing edge to upper side first."""
    beta = np.linspace(0, 2*np.pi, samples, endpoint=False)
    x = (1 + np.cos(beta)) / 2
    h = np.sign(np.sin(beta)) * 0.6 * (0.2969*np.sqrt(x) - 0.126*x - 0.3516*x**2
                                        + 0.2843*x**3 - 0.1036*x**4)
    return x,h


def analytic(c):
    """Closed symmetric 12% section, quarter-chord pitch axis."""
    span, chord, twist = np.array(c.sections).T
    # Retain authored positions when a regular station coincides to roundoff.
    authored = span[span >= c.root]
    regular = np.linspace(c.root, 1, 25)
    extra = [f for f in regular if np.min(abs(authored-f)) > 1e-9]
    stations = np.sort(np.r_[authored, extra])
    x,h = symmetric_section()
    rings = []
    for f in stations:
        width = np.interp(f, span, chord)
        pitch = np.deg2rad(np.interp(f, span, twist) + c.collective_deg)
        a, b = np.cos(pitch), np.sin(pitch)
        rings.append(np.column_stack((
            np.full_like(x, f*c.radius_m), -c.rotation*width*((x-.25)*a + h*b),
            width*((x-.25)*b - h*a))))
    return [rotate(rings, np.deg2rad(c.phase_deg) + 2*np.pi*i/c.blade_count)
            for i in range(c.blade_count)]


def assembly(c, directory):
    """Read the posed KATANA CAD handoff once. Never execute its converters."""
    root = Path(directory)
    m = json.loads((root / "manifest.json").read_bytes())
    if (m["type"], m["schema_version"], m["units"]) != ("katana.cad-handoff", 1, "mm"):
        raise ValueError("Expected a KATANA v1 millimetre handoff")
    data = (root / "sections-assembly.csv").read_bytes()
    if hashlib.sha256(data).hexdigest() != m["files"]["sections-assembly.csv"]["sha256"]:
        raise ValueError("Assembly digest mismatch")
    if (m["assembly"]["blade_count"] != c.blade_count
            or not np.isclose(c.collective_deg, m["collective_deg"], atol=1e-5)):
        raise ValueError("Match the case blade count and collective to the CAD pose")
    sections = m["sections"]
    if len(sections) < 2 or len({s["point_count"] for s in sections}) != 1:
        raise ValueError("Require at least two matched section rings")
    rows = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    blades = []
    for i in range(c.blade_count):
        rings = []
        for j, record in enumerate(sections):
            points = []
            for k in range(record["point_count"]):
                row = next(rows, None)
                if row is None or tuple(int(row[l]) for l in ("blade", "section", "point")) != (i, j, k):
                    raise ValueError("Incomplete or reordered KATANA assembly")
                points.append([float(row[l])*.001 for l in ("y_mm", "x_mm", "z_mm")])
            rings.append(points)
        # Rotate the reference blade to +X. KATANA positive lift is +Z.
        angle = np.deg2rad(m["assembly"]["azimuth_deg"]) + i*2*np.pi/c.blade_count
        blade = rotate(np.array(rings)*[1, -1, -1], -angle)
        tip = sections[-1]
        edge = blade[-1, tip["leading_edge_index"]]
        trailing = (blade[-1, tip["trailing_edge_upper_index"]]
                    + blade[-1, tip["trailing_edge_lower_index"]])/2
        if c.rotation*(trailing[1]-edge[1]) >= 0:
            raise ValueError("Case rotation disagrees with the KATANA blade hand")
        if not np.isclose((.75*edge + .25*trailing)[0], c.radius_m, rtol=.03):
            raise ValueError("Set radius to posed tip quarter-chord distance within 3%")
        blades.append(rotate(blade, 2*np.pi*i/c.blade_count + np.deg2rad(c.phase_deg)))
    if next(rows, None) is not None:
        raise ValueError("Unexpected assembly rows")
    return blades


def loft(rings, *, paired=False):
    """Consistent strip winding, shared perimeter vertices and closed end caps."""
    if not np.isfinite(rings).all():
        raise ValueError("Invalid surface coordinates")
    if np.all(np.linalg.norm(rings[:, 0]-rings[:, -1], axis=1) < 1e-10):
        rings = rings[:, :-1]
    n, p, _ = rings.shape
    if p < 4:
        raise ValueError("Section needs at least four points")
    points = rings.reshape(-1, 3)
    a = np.arange((n-1)*p)
    b = a + 1 - p*((a+1) % p == 0)
    i, j, k = a[:p], b[:p], (n-1)*p
    sides = np.vstack((np.c_[a, b, a+p], np.c_[a+p, b, b+p]))
    if paired:
        # Analytic rings have matching x samples above and below the chord.
        # Bridge them instead of stretching a centre fan to the thin edges.
        h = p//2
        q = np.arange(1, h-1)
        cap = np.vstack(([0,1,p-1], np.c_[q,q+1,p-q], np.c_[q+1,p-q-1,p-q],
                         [h-1,h,h+1]))
        faces = np.vstack((sides, cap[:,::-1], cap+k))
    else:
        points = np.vstack((points, rings[[0,-1]].mean(axis=1)))
        faces = np.vstack((sides, np.c_[j,i,i*0+n*p], np.c_[i+k,j+k,i*0+n*p+1]))
    v, w, x = points[faces].transpose(1, 0, 2)
    normals = np.cross(w-v, x-v)
    volume = np.sum(v*normals)/6
    if abs(volume) < 1e-15 or np.any(np.linalg.norm(normals, axis=1) < 1e-16):
        raise ValueError("Collapsed blade triangles or empty blade volume")
    return points, faces if volume > 0 else faces[:, ::-1], float(abs(volume))


def surface(case, katana=None, *, rings=None):
    if rings is None:
        rings = assembly(case, katana) if katana else analytic(case)
    vertices, faces, volume, offset = [], [], 0., 0
    for blade in rings:
        p, f, v = loft(blade, paired=not katana)
        vertices.append(p)
        faces.append(f + offset)
        volume += v
        offset += len(p)
    p, f = np.vstack(vertices), np.vstack(faces)
    return p, f, dict(source="KATANA posed rings" if katana else "assumed NACA 0012",
                      volume_m3=volume, triangles=len(f), bounds_m=[p.min(0).tolist(), p.max(0).tolist()])


def stl_bytes(p, f):
    triangles = p[f]
    a, b, c = triangles.transpose(1, 0, 2)
    normals = np.cross(b-a, c-a)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    records = np.zeros(len(f), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
    records["n"], records["v"] = normals, triangles
    return b"Vortex rotor [m]".ljust(80, b" ") + len(f).to_bytes(4, "little") + records.tobytes()


def write_stl(path, p, f):
    Path(path).write_bytes(stl_bytes(p, f))
