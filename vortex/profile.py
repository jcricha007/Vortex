"""Sample a line through saved Vortex, VTK or OpenFOAM fields using VTK."""
import argparse
from pathlib import Path

import numpy as np

from .output import csv_text


def profile(volume, start, end, samples):
    import vtk
    from .volume import points

    if type(samples) is not int or not 2 <= samples <= 100000:
        raise ValueError("Choose 2 to 100000 samples")
    ends = np.asarray([start, end], dtype=float)
    if ends.shape != (2,3) or not np.isfinite(ends).all() or np.array_equal(*ends):
        raise ValueError("Choose two distinct finite XYZ points in metres")
    xyz = np.linspace(*ends, samples)
    probes = vtk.vtkPolyData()
    query = xyz.copy()
    if volume.source.startswith("Revolved mean"):
        # Read the axis-limit ring rather than extrapolating through its tiny bore.
        center = np.linalg.norm(query[:, :2], axis=1)==0
        query[center, 0] = volume.mesh.GetPoint(0)[0]
    probes.SetPoints(points(query))
    read = vtk.vtkProbeFilter()
    read.SetInputData(probes)
    read.SetSourceData(volume.mesh)
    read.Update()
    fields = read.GetOutput().GetPointData()
    mask = fields.GetArray("vtkValidPointMask")
    names = {k:fields.GetArray(k) for k in volume.fields}
    rows = []
    for i, (x,y,z) in enumerate(xyz):
        valid = bool(mask.GetTuple1(i))
        row = dict(distance_m=float(np.linalg.norm(xyz[i]-xyz[0])), x_m=x, y_m=y, z_m=z, valid=valid)
        for key, array in names.items():
            value = array.GetTuple1(i) if valid and array else None
            row["field_"+key] = value if value is not None and np.isfinite(value) else None
        if volume.velocity:
            vector = fields.GetArray(volume.velocity)
            for j,k in enumerate("xyz"):
                row["velocity_"+k+"_m_s"] = vector.GetComponent(i,j) if valid else None
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--start", nargs=3, type=float, required=True)
    parser.add_argument("--end", nargs=3, type=float, required=True)
    parser.add_argument("--samples", type=int, default=101)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        from .volume import load
        data = load(args.input)
        rows = profile(data, args.start, args.end, args.samples)
        count = sum(r["valid"] for r in rows)
        if not count:
            raise ValueError("No samples intersect the volume")
        with args.out.open("x", encoding="utf-8", newline="") as f:
            f.write(csv_text(rows))
        print(f"{count} of {args.samples} samples inside {data.source}")
    except (ValueError, OSError, KeyError, ImportError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
