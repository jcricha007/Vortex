"""Prepare, run and audit an isolated steady rotating-frame case."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

import numpy as np

from . import foam_runtime, hover_mesh
from .case import Case
from .foam_dicts import dictionaries
from .geometry import inspect_skin
from .output import csv_text
from .surface import surface, write_stl


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")


def prepare(case, out, katana=None, resolution=8, mesh="auto"):
    if len(case.stages()) != 1:
        raise ValueError("MRF requires an isolated rotor. Disable the second stage first.")
    if not 6 <= resolution <= 16:
        raise ValueError("Choose 6-16 background cells/R")
    if mesh not in ("auto", "snappy"):
        raise ValueError("Choose auto or snappy meshing")
    fitted = mesh == "auto" and katana is None and hover_mesh.matches(case, resolution)
    p, f, report = surface(case, katana)
    report.update(inspect_skin(p, f, case.blade_count))
    if (max(abs(p[:, 2])) > .23*case.radius_m
            or max(np.linalg.norm(p[:, :2], axis=1)) > 1.13*case.radius_m):
        raise ValueError("Blade extends beyond the rotating zone clearance")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    for key, body in dictionaries(case, resolution, fitted=fitted).items():
        path = out / key
        path.parent.mkdir(exist_ok=True)
        path.write_text(body, encoding="ascii", newline="\n")
    stl = out / "constant/triSurface/rotor.stl"
    stl.parent.mkdir()
    write_stl(stl, p, f)
    save(out / "case.json", case.data())
    (out / "rotor.foam").touch()
    report["mesh"] = hover_mesh.NAME if fitted else "snappy"
    if fitted:
        report["mesh_sha256"] = hover_mesh.DIGEST
    report.update(background_cells_R=resolution, status="prepared",
                  stl_sha256=hashlib.sha256(stl.read_bytes()).hexdigest())
    save(out / "preparation.json", report)
    return report


def mesh_report(log):
    metrics = {}
    for name, pattern in [
        ("cells", r"^\s*cells:\s*"), ("min_volume_m3", r"Min volume = "),
        ("max_nonorthogonality_deg", r"non-orthogonality Max:\s*"),
        ("max_skewness", r"Max skewness = "), ("failed_checks", r"Failed\s+")]:
        m = re.search(pattern + r"([+\-.0-9eE]+)", log, re.M)
        if m:
            metrics[name] = float(m.group(1).rstrip("."))
    metrics["accepted"] = bool(re.search(r"^\s*Mesh OK\.\s*$", log, re.M)
                               and "Failed " not in log and "FOAM FATAL" not in log
                               and metrics.get("cells", 0) > 0 and metrics.get("min_volume_m3", 0) > 0)
    return metrics


def components(path):
    values = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        row = np.array(line.replace("(", " ").replace(")", " ").split(), dtype=float)
        if len(row) not in (10, 13) or not np.isfinite(row).all():
            raise ValueError(f"Invalid force or moment row in {path.name}")
        if not np.allclose(row[1:4], row[4:].reshape(-1, 3).sum(0), rtol=2e-5, atol=1e-7):
            raise ValueError("Total differs from the pressure and viscous components")
        # Reaction on the blades is opposite to momentum added to the air.
        values[row[0]] = -row[[3, 6, 9]]
    return values


def integrate(root, case):
    force, moment = (components(root / f"{name}.dat") for name in ("force", "moment"))
    if not force or force.keys() != moment.keys():
        raise ValueError("Missing or unpaired OpenFOAM samples")
    history = []
    for t in sorted(force):
        f, fp, fv = force[t]
        q, qp, qv = moment[t]
        history.append(dict(step=t, thrust_N=f, pressure_N=fp, shear_N=fv, torque_Nm=q,
                            pressure_Nm=qp, shear_Nm=qv, shaft_power_W=q*case.rotation*case.omega))
    return history


def summarize(out):
    case = Case.read(out / "case.json")
    hist = integrate(out / "postProcessing/rotorLoads/0", case)
    (out / "mrf-history.csv").write_text(csv_text(hist), newline="\n")
    log = (out / "log.simpleFoam").read_text(errors="replace")
    residuals = re.findall(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", log)
    report = dict(last=hist[-1], residuals={k:float(v) for k,v in residuals},
                  solver_converged="SIMPLE solution converged" in log)
    if len(hist) >= 100:
        loads = np.array([[x["thrust_N"], x["torque_Nm"]] for x in hist[-100:]])
        report["relative_range_100"] = (np.ptp(loads, axis=0)/np.maximum(abs(loads.mean(0)), 1e-9)).tolist()
    y = out / "postProcessing/yPlus/0/yPlus.dat"
    if y.exists():
        rows = [line.split() for line in y.read_text().splitlines() if "rotor" in line.split()]
        if rows:
            report["y_plus_min_max_mean"] = list(map(float, rows[-1][-3:]))
    save(out / "mrf-summary.json", report)
    return report


def run(out):
    out = Path(out).resolve()
    report = json.loads((out / "preparation.json").read_text())
    mesh = report.get("mesh", "snappy")
    if mesh not in ("snappy", hover_mesh.NAME):
        raise ValueError("Unknown mesh in preparation report")
    fitted = mesh == hover_mesh.NAME
    meshing = [] if fitted else [["blockMesh"], ["snappyHexMesh", "-overwrite"]]
    commands = [
        ["surfaceCheck", "-checkSelfIntersection", "constant/triSurface/rotor.stl"],
        *meshing, ["topoSet"],
        ["checkMesh", "-allGeometry", "-allTopology"], ["simpleFoam"]]
    runtime = foam_runtime.inspect()
    if not runtime["available"]:
        raise ValueError(runtime["reason"])
    if report["stl_sha256"] != hashlib.sha256((out / "constant/triSurface/rotor.stl").read_bytes()).hexdigest():
        raise ValueError("Rotor changed after preparation")
    if (out / "constant/polyMesh").exists() or (out / "postProcessing").exists():
        raise ValueError("Prepare a fresh directory to preserve existing mesh and results")
    with (out / "runtime.json").open("x", encoding="utf-8") as stream:
        json.dump(runtime, stream, indent=2, allow_nan=False)
    for cmd in commands:
        name = cmd[0]
        if fitted and name == "topoSet":
            hover_mesh.install(out, report)
        path = out / ("log." + name)
        print(f"Running {name} in {out}", flush=True)
        with path.open("xb") as stream:
            status = subprocess.run(foam_runtime.argv(runtime, cmd), cwd=out, stdout=stream, stderr=subprocess.STDOUT)
        log = path.read_text(errors="replace")
        if name == "checkMesh":
            mesh = mesh_report(log)
            mesh["accepted"] &= status.returncode == 0
            save(out / "mesh-report.json", mesh)
            if not mesh["accepted"]:
                raise ValueError("Mesh rejected. Inspect log.checkMesh and mesh-report.json")
        if status.returncode or "FOAM FATAL" in log:
            raise ValueError(f"{name} failed. Inspect {path.name}")
        if name == "surfaceCheck" and ("Surface is closed" not in log or
                re.search(r"Found [1-9]\d* self.intersection|illegal triangles\s*:\s*[1-9]", log, re.I)):
            raise ValueError("Inspect the rotor closure and intersections in log.surfaceCheck")
        if name == "topoSet" and not re.search(r"rotorZone now size [1-9]\d*", log):
            raise ValueError("Missing or empty rotating zone in log.topoSet")
    return summarize(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    create = sub.add_parser("prepare")
    create.add_argument("case")
    create.add_argument("--out", required=True, type=Path)
    create.add_argument("--katana", type=Path)
    create.add_argument("--mesh", choices=("auto", "snappy"), default="auto",
                        help="Use the fitted grid for the stock hover example or force snappyHexMesh")
    create.add_argument("--resolution", type=int, default=8)
    for action in ("run", "report"):
        sub.add_parser(action).add_argument("out", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "prepare":
            result = prepare(Case.read(args.case), args.out, args.katana, args.resolution, args.mesh)
        elif args.action == "run":
            result = run(args.out)
        else:
            result = summarize(args.out)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
