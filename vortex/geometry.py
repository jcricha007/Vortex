"""Prepare and inspect SI blade surfaces independently of OpenFOAM."""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np

from .case import Case
from .output import csv_text
from .surface import analytic, assembly, stl_bytes, surface


def inspect_skin(vertices, faces, blades):
    """Check topology at the actual float32 precision used by binary STL."""
    v = np.ascontiguousarray(vertices, dtype="<f4")
    if not np.isfinite(v).all() or not len(v) or not len(faces):
        raise ValueError("Empty or non-finite surface")
    v[v == 0] = 0  # canonicalize signed zero before comparing bytes
    if len(np.unique(v.view("V12"))) != len(v):
        raise ValueError("Coincident vertices at STL precision. Check stations and blade overlap.")
    if faces.min() < 0 or faces.max() >= len(v) or len(faces) % blades:
        raise ValueError("Invalid blade connectivity")
    # Every directed edge occurs once and has exactly one reversed neighbour.
    f = faces.astype(np.int64)
    other = np.roll(f, -1, axis=1)
    edges = np.sort((f*len(v)+other).ravel())
    if np.any(np.diff(edges) == 0) or not np.array_equal(edges, np.sort((other*len(v)+f).ravel())):
        raise ValueError("Open, non-manifold or inconsistently oriented blade skin")
    a, b, c = v.astype(float)[f].transpose(1, 0, 2)
    cross = np.cross(b-a, c-a)
    areas = np.linalg.norm(cross, axis=1)*.5
    volumes = np.sum(a*cross, axis=1).reshape(blades, -1).sum(axis=1)/6
    if np.any(areas <= 0) or np.any(volumes <= 0):
        raise ValueError("Collapsed triangle or nonpositive signed blade volume in STL")
    sides = np.stack([np.linalg.norm(e, axis=1) for e in (a-b, b-c, c-a)])
    return dict(vertices=len(v), triangles=len(f), volume_m3=float(volumes.sum()),
                blade_volumes_m3=volumes.tolist(), area_m2=float(areas.sum()),
                min_edge_m=float(sides.min()), min_face_m2=float(areas.min()),
                max_length_to_altitude=float(np.max(sides.max(axis=0)**2/(2*areas))),
                bounds_m=[v.min(0).tolist(), v.max(0).tolist()],
                max_radius_m=float(np.linalg.norm(v[:, :2], axis=1).max()),
                closed_oriented=True)


def blade_rows(c, stage):
    span, chord, twist = np.asarray(c.sections).T
    radii = np.unique(np.r_[c.root, span[span >= c.root]])
    widths = np.interp(radii, span, chord)
    pitch = np.interp(radii, span, twist) + c.collective_deg
    rows = [dict(stage=stage, r_R=f, r_m=f*c.radius_m, chord_m=w, pitch_deg=theta,
                 local_solidity=c.blade_count*w/(2*np.pi*f*c.radius_m))
            for f,w,theta in zip(radii, widths, pitch)]
    area = np.sum(.5*(widths[:-1]+widths[1:])*np.diff(radii))*c.radius_m*c.blade_count
    return rows, float(area/(np.pi*c.radius_m**2))


def prepare(case, katana=None, katana2=None, *, primary_rings=None):
    """Build the same posed geometry for inspection, preview and STL export."""
    if katana2 and len(case.stages()) != 2:
        raise ValueError("A second KATANA handoff requires an enabled secondary rotor")
    report = dict(schema="vortex.geometry/1", units="m", stages=[], warnings=[])
    points, faces, rows, preview, files = [], [], [], [], {}
    offset = 0
    for i, (c, gap) in enumerate(case.stages(), 1):
        source = katana if i == 1 else katana2
        if i==1 and primary_rings is not None:
            if source or len(primary_rings)!=c.blade_count:
                raise ValueError("Expected one posed ring set per primary blade")
            rings=primary_rings
            p, f, meta = surface(c, True, rings=rings)
        else:
            rings = assembly(c, source) if source else analytic(c)
            p, f, meta = surface(c, source, rings=rings)
        z = gap*c.radius_m
        p[:,2] += z
        quality = inspect_skin(p, f, c.blade_count)
        stations, solidity = blade_rows(c, i)
        rows.extend(stations)
        name = f"rotor-{i}.stl"
        files[name] = stl_bytes(p, f)
        zone = (quality["max_radius_m"] <= 1.13*c.radius_m and
                np.max(abs(p[:,2]-z)) <= .23*c.radius_m)
        report["stages"].append(dict(stage=i, source=meta["source"], origin_z_m=z,
            rotation=c.rotation, phase_deg=c.phase_deg, blade_count=c.blade_count,
            projected_solidity=solidity, zone_clearance_ok=bool(zone),
            sha256=hashlib.sha256(files[name]).hexdigest(), **quality))
        if not zone:
            report["warnings"].append(f"Rotor {i} extends beyond the isolated MRF clearance.")
        if quality["max_length_to_altitude"] > 1000:
            report["warnings"].append(f"Rotor {i} has slender triangles. Inspect the trailing edge.")
        # Browser preview uses the first blade at its actual clocking. Keep the
        # complete surfaces in the STL files even on very dense imported lofts.
        first = rings[0]
        ids = np.unique(np.linspace(0, len(first)-1, min(40, len(first))).round().astype(int))
        contour = np.arange(0, first.shape[1], max(1, int(np.ceil(first.shape[1]/32))))
        preview.append(((first[ids][:,contour] + [0,0,z])/c.radius_m).round(7).tolist())
        faces.append(f+offset)
        points.append(p)
        offset += len(p)

    if len(points) == 2:
        b1,b2 = (s["bounds_m"] for s in report["stages"])
        clearance = b2[0][2]-b1[1][2]
        report["axial_envelope_gap_m"] = clearance
        if clearance <= 0:
            report["warnings"].append("Axial envelopes overlap or touch. Check blade interference through a full turn.")
    files["assembly.stl"] = stl_bytes(np.vstack(points), np.vstack(faces))
    files["stations.csv"] = csv_text(rows)
    files["case.json"] = json.dumps(case.data(), allow_nan=False, indent=2)+"\n"
    report["assembly_sha256"] = hashlib.sha256(files["assembly.stl"]).hexdigest()
    files["geometry.json"] = json.dumps(report, allow_nan=False, indent=2)+"\n"
    return report, preview, files


def bundle(files):
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as z:
        for name, body in files.items():
            z.writestr(name, body)
    return data.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("--katana", type=Path, help="posed primary KATANA handoff directory")
    parser.add_argument("--katana2", type=Path, help="posed secondary KATANA handoff directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        report, _, files = prepare(Case.read(args.case), args.katana, args.katana2)
        args.out.mkdir(parents=True, exist_ok=False)
        for name, body in files.items():
            (args.out / name).write_bytes(body if isinstance(body, bytes) else body.encode())
        print(files["geometry.json"])
    except (OSError, ArithmeticError, KeyError, IndexError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
