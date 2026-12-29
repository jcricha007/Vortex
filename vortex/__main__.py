"""Run from the checkout with python -m vortex."""
import argparse
import csv
import itertools
import json
import os
import sys
from pathlib import Path

# These grids consist of many small matrix products. Avoid thread fan-out.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from .case import Case, katana_sections, pyhyp_planform
from .output import csv_text, records
from .solver import Run
from .polars import read_grid


def parser():
    p = argparse.ArgumentParser(description="Vortex | isolated and coaxial rotor CFD")
    actions = p.add_subparsers(dest="command", required=True)
    ui = actions.add_parser("serve", help="local browser workbench")
    ui.add_argument("--port", type=int, default=0)
    ui.add_argument("--no-browser", action="store_true")
    ui.add_argument("--project",type=Path,help="open a Vortex case or VALINOR project without solving")
    ui.add_argument("--document",help="Vortex case document ID within VALINOR")
    ui.add_argument("--katana-root", type=Path, help="trusted checkout containing katana_app")
    run = actions.add_parser("run", help="one case or Cartesian sweep")
    run.add_argument("case", type=Path)
    run.add_argument("--out", type=Path, required=True, help="fresh output directory")
    geometry = run.add_mutually_exclusive_group()
    geometry.add_argument("--stations", type=Path, help="KATANA stations.csv to substitute")
    geometry.add_argument("--pyhyp", type=Path, help="Rotor generator .dat with pitch in the sections")
    run.add_argument("--radius-mm", type=float)
    run.add_argument("--blades", type=int)
    run.add_argument("--root-cutout", type=float, help="inner aerodynamic radius as r/R")
    run.add_argument("--inflow", type=float, help="axial speed in m/s")
    run.add_argument("--rpm", type=float, nargs="+")
    run.add_argument("--collective", type=float, nargs="+", help="degrees")
    run.add_argument("--cells", type=int, nargs="+", help="cells per radius")
    run.add_argument("--tip-subdivisions",type=int,choices=(1,2,4,8),help="blade quadrature beyond 0.9 R")
    run.add_argument("--max-steps", type=int)
    run.add_argument("--polar-grid", type=Path, help="KATANA or NeuralFoil grid CSV")
    run.add_argument("--domain", type=float, nargs="+", help="domain scale, 1 to 2")
    run.add_argument("--spacing", type=float, nargs="+", help="activate second disk at specified z/R values")
    run.add_argument("--rotation", type=int, choices=[-1,1], help="secondary sign, about +Z")
    run.add_argument("--primary-rotation", type=int, choices=[-1,1])
    run.add_argument("--primary-phase", type=float)
    run.add_argument("--secondary-phase", type=float)
    run.add_argument("--secondary-blades", type=int)
    run.add_argument("--secondary-collective", type=float)
    speed = run.add_mutually_exclusive_group()
    speed.add_argument("--secondary-rpm", type=float)
    speed.add_argument("--rpm-ratio", type=float)
    return p


def cases(args):
    case = Case.read(args.case)
    base = case.data()
    if args.tip_subdivisions is not None:
        base["tip_subdivisions"] = args.tip_subdivisions
    if args.stations:
        base["sections"], base["source_notes"] = katana_sections(
            args.stations.read_text(encoding="utf-8-sig"))
        base["name"] = "KATANA station study"
    if args.pyhyp:
        base.update(pyhyp_planform(args.pyhyp.read_text(encoding="utf-8-sig")))
    if args.radius_mm is not None:
        base["radius_m"] = args.radius_mm / 1000
    if args.blades is not None:
        base["blade_count"] = args.blades
    if args.root_cutout is not None:
        base["root_cutout"] = args.root_cutout
    if args.inflow is not None:
        base["axial_m_s"] = args.inflow
    if args.max_steps is not None:
        base["max_steps"] = args.max_steps
    if args.polar_grid:
        path = args.polar_grid
        sidecar = path.with_suffix(".source.txt")
        source = sidecar.read_text(encoding="utf-8").strip() if sidecar.is_file() else path.name
        base.update(polar=None, zero_lift_deg=None, polar_grid=read_grid(path.read_text(encoding="utf-8-sig"), source))
    points = itertools.product(args.rpm or [case.rpm], args.collective or [base["collective_deg"]],
                               args.cells or [case.cells_per_radius], args.domain or [case.domain_scale],
                               args.spacing or [None])
    if args.primary_rotation is not None:
        base["rotation"] = args.primary_rotation
    if args.primary_phase is not None:
        base["phase_deg"] = args.primary_phase
    overrides = {k:v for k,v in dict(rotation=args.rotation, phase_deg=args.secondary_phase,
                blade_count=args.secondary_blades, collective_deg=args.secondary_collective,
                rpm=args.secondary_rpm, rpm_ratio=args.rpm_ratio).items() if v is not None}
    if overrides and not args.spacing and len(case.stages()) < 2:
        raise ValueError("Enable the second stage with --spacing before adjusting its controls")
    plan = []
    for rpm, pitch, n, scale, spacing in points:
        second = dict(case.secondary or {})
        if spacing is not None:
            second.update(spacing_R=spacing, enabled=True)
        if "rpm" in overrides:
            second.pop("rpm_ratio", None)
        if "rpm_ratio" in overrides:
            second.pop("rpm", None)
        second.update(overrides)
        plan.append(Case.parse(dict(base, rpm=rpm, collective_deg=pitch, cells_per_radius=n,
                                    domain_scale=scale, secondary=second or None)))
    return plan


def run_cases(args):
    plan = cases(args)
    args.out.mkdir(parents=True, exist_ok=False)
    rows = []
    for i, case in enumerate(plan, 1):
        dest = args.out if len(plan) == 1 else args.out / f"point-{i:03d}"
        print(f"[{i}/{len(plan)}] {case.rpm:g} rpm, {case.collective_deg:g} deg, "
              f"{case.cells_per_radius} cells/R", flush=True)
        result = Run(case).solve()
        if dest != args.out:
            dest.mkdir()
        for name, text in records(result).items():
            (dest / name).write_text(text, encoding="utf-8", newline="\n")
        s = result["summary"]
        print(json.dumps(s, indent=2, allow_nan=False))
        for note in result["warnings"]:
            print("  *", note)
        stages = result["stages"]
        rows.append({"point": i, "rpm": case.rpm, "collective_deg": case.collective_deg,
                     "spacing_R": case.secondary["spacing_R"] if len(stages)>1 else None,
                     "T1_N": stages[0]["summary"]["thrust_N"], "Q1_Nm": stages[0]["summary"]["torque_Nm"],
                     "T2_N": stages[1]["summary"]["thrust_N"] if len(stages)>1 else None,
                     "Q2_Nm": stages[1]["summary"]["torque_Nm"] if len(stages)>1 else None,
                     "cells_per_radius": case.cells_per_radius, "domain_scale": case.domain_scale,
                     "bemt_thrust_N": result["reference"]["thrust_N"],
                     "bemt_torque_Nm": result["reference"]["torque_Nm"], **s})
        if len(plan) > 1:
            (args.out / "sweep.csv").write_text(csv_text(rows), encoding="utf-8", newline="\n")
    return 0 if all(row["converged"] for row in rows) else 2


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command == "serve":
            if args.katana_root:
                from .katana import use_checkout
                use_checkout(args.katana_root)
            from .server import serve
            if args.document and not args.project:
                raise ValueError("--document requires --project")
            from .valinor import startup
            serve(args.port, not args.no_browser, startup(args.project,args.document) if args.project else None)
            return 0
        return run_cases(args)
    except (OSError, ValueError, ArithmeticError, csv.Error, RecursionError) as exc:
        print(f"Vortex: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
