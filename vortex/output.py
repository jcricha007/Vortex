"""Portable run records. The same bytes go to the CLI directory and browser ZIP."""
import csv
import hashlib
import io
import json
import zipfile

import numpy as np

from . import __version__


def csv_text(rows):
    data = io.StringIO(newline="")
    writer = csv.DictWriter(data, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return data.getvalue()


def vtk(field):
    """Meridional slice, x = axial z, y = radius, positive third axis = swirl."""
    z, r = field["z_m"], field["r_m"]
    nz, nr = len(z), len(r)
    output = io.StringIO()
    output.write(
        "# vtk DataFile Version 3.0\n"
        "Vortex meridional slice: axial, radial, azimuthal (SI)\n"
        "ASCII\nDATASET STRUCTURED_POINTS\n"
        f"DIMENSIONS {nz} {nr} 1\n"
        f"ORIGIN {z[0]} {r[0]} 0\nSPACING {z[1]-z[0]} {r[1]-r[0]} 1\n"
        f"POINT_DATA {nz * nr}\nVECTORS velocity_m_s double\n"
    )
    components = ("axial_m_s", "radial_m_s", "swirl_m_s")
    np.savetxt(output, np.column_stack([np.ravel(field[k]) for k in components]), fmt="%.12g")
    for key in (*components, "pressure_Pa"):
        output.write(f"SCALARS {key} double 1\nLOOKUP_TABLE default\n")
        np.savetxt(output, np.ravel(field[key]), fmt="%.12g")
    return output.getvalue()


def records(result):
    rings = result["rings"]
    rows = [dict(zip(rings, vals)) for vals in zip(*rings.values(), strict=True)]
    report = {
        "version": __version__, "model": "axisymmetric blade-element actuator disk",
        "summary": result["summary"], "warnings": result["warnings"],
        "stages": [{k:v for k,v in s.items() if k != "rings"} for s in result["stages"]],
    }
    files = {
        "case.json": json.dumps(result["case"], allow_nan=False, indent=2) + "\n",
        "bemt.json": json.dumps(result["reference"], allow_nan=False, indent=2) + "\n",
        "summary.json": json.dumps(report, allow_nan=False, indent=2) + "\n",
        "rings.csv": csv_text(rows),
        "history.csv": csv_text(result["history"]),
        "field.vtk": vtk(result["field"]),
    }
    c = result["case"]
    if "coverage" in result:
        files["polar-coverage.json"] = json.dumps(result["coverage"], indent=2, allow_nan=False)+"\n"
        files["polar-strips.csv"] = csv_text(result["coverage"]["strips"])
    for i, stage in enumerate(result["stages"][1:], 2):
        data = stage["rings"]
        files[f"rings-{i}.csv"] = csv_text([dict(zip(data, v)) for v in zip(*data.values(), strict=True)])
    if not c["polar"] and not c["polar_grid"]:
        files["ccblade.csv"] = csv_text([{
            "radius_m": c["radius_m"], "root_m": c["radius_m"]*result["summary"]["active_root_fraction"],
            "blades": c["blade_count"], "r_m": row["r_over_R"]*c["radius_m"],
            "chord_m": row["chord_m"], "pitch_deg": row["pitch_deg"],
            "omega_rad_s": c["rpm"]*np.pi/30, "rho": c["density_kg_m3"], "axial_m_s": c["axial_m_s"],
        } for row in rows])
    if result["summary"]["converged"]:
        from .loads import blade_loads
        loads, strips, roots = blade_loads(result)
        loads["inputs_sha256"] = {
            name: hashlib.sha256(text.encode("utf-8")).hexdigest()
            for name, text in files.items()
            if name in ("case.json", "summary.json") or name.startswith("rings")
        }
        files["blade-loads.json"] = json.dumps(loads, allow_nan=False, indent=2)+"\n"
        files["blade-strips.csv"] = csv_text(strips)
        files["blade-roots.csv"] = csv_text(roots)
        files["blade-cuts.csv"] = csv_text([dict(stage=s["stage"], **row)
                                            for s in loads["stages"] for row in s["cuts"]])
    if "wake" in result:
        from .wake import wake_files
        files.update(wake_files(result))
    if "trim" in result:
        files["trim.json"] = json.dumps(result["trim"], allow_nan=False, indent=2)+"\n"
        files["trim.csv"] = csv_text(result["trim"]["trials"])
    return files


def archive(result):
    return pack(records(result))


def pack(files):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            z.writestr(name, data)
    return buffer.getvalue()
