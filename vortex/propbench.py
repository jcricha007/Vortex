"""Compare a single rotor against UIUC-style propeller geometry and performance tables."""
import argparse
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from . import __version__
from .case import Case, number
from .measure import statistics_for
from .output import csv_text
from .solver import Run
from .study import stats

GEOMETRY = ("r/r", "c/r", "beta")
STATIC = ("rpm", "ct", "cp")
TUNNEL = ("j", "ct", "cp", "eta")


def _table(text, headers):
    if not isinstance(text, str) or len(text) > 500000:
        raise ValueError("Choose a plain text data table under 500 kB")
    lines = [s.split() for s in text.lstrip("\ufeff").splitlines() if s.strip()]
    if len(lines) < 2 or tuple(s.lower() for s in lines[0]) not in headers:
        raise ValueError("Expected columns " + " or ".join(" ".join(h) for h in headers))
    header = tuple(s.lower() for s in lines[0])
    if any(len(row) != len(header) for row in lines[1:]):
        raise ValueError("Inconsistent data table columns")
    return header, [[number(float(s), k) for s, k in zip(row, header)] for row in lines[1:]]


def geometry(text, diameter_m, blades, *, name="Imported propeller", cells=12):
    _, table = _table(text, [GEOMETRY])
    radius = number(diameter_m, "Diameter in metres")/2
    stations = [(span, chord*radius, pitch) for span, chord, pitch in table]
    return Case(schema="vortex.case/1", name=name, sections=stations, blade_count=blades,
                radius_m=radius, root_cutout=max(.05, stations[0][0]), collective_deg=0.,
                rotation=1, rpm=1000., axial_m_s=0., density_kg_m3=1.225, viscosity_m2_s=1.5e-5,
                speed_of_sound_m_s=340.8, cells_per_radius=cells, max_steps=6500, wake_enabled=False,
                source_notes=["UIUC-format r/R c/R beta. Geometry SHA256 "+hashlib.sha256(text.encode()).hexdigest(),
                              "Assumed air properties. Pitch is given directly at each station."])


def coefficients(summary, rpm, diameter, density, advance):
    n = rpm/60
    ct = summary["thrust_N"]/(density*n**2*diameter**4)
    cp = summary["shaft_power_W"]/(density*n**3*diameter**5)
    return dict(prop_CT=ct, prop_CP=cp, eta=advance*ct/cp if cp > 0 else None)


def compare(case, text, source, rpm=None, emit=None):
    if not isinstance(source, str) or not source.strip() or len(source) > 300:
        raise ValueError("Supply a table name up to 300 characters")
    if len(case.stages()) != 1:
        raise ValueError("Use one rotor for propeller coefficients")
    header, data = _table(text, [STATIC, TUNNEL])
    if len(data) > 250:
        raise ValueError("Split performance tables above 250 points")
    if header == TUNNEL:
        rpm = number(rpm, "Wind tunnel test rpm")
    elif rpm is not None:
        raise ValueError("Static tables already include rpm")
    diameter = 2*case.radius_m
    points = []
    for values in data:
        x, ct, cp, *eff = values
        speed, advance = (x, 0.) if header == STATIC else (rpm, x)
        if advance < 0:
            raise ValueError("Negative advance ratio is unsupported")
        axial = advance*(speed/60)*diameter
        replace(case, rpm=speed, axial_m_s=axial)
        points.append((speed, advance, axial, ct, cp, eff))
    cache, rows = {}, []
    for i, (speed, advance, axial, ct, cp, eff) in enumerate(points, 1):
        def notify(step, _):
            if emit:
                emit(point=i, total=len(points), step=step)
        notify(0, None)
        key = (speed, advance)
        if ct <= 0 or cp <= 0:
            status, predicted, warning, coverage = "excluded", {}, "Measured point outside positive powered operation.", {}
        else:
            if key not in cache:
                operating = replace(case, rpm=speed, axial_m_s=axial, wake_enabled=False)
                try:
                    result = Run(operating).solve(notify)
                    check = stats(result, operating, {})
                    status = "compared" if check["status"] == "eligible" else check["status"]
                    warning = " | ".join(s for s in (check["reason"], check["warnings"]) if s)
                    predicted = (coefficients(result["summary"], speed, diameter, case.density_kg_m3, advance)
                                 if result["summary"]["converged"] else {})
                    coverage = result["coverage"]["stages"][0]
                    cache[key] = status, predicted, warning, coverage
                except (ValueError, ArithmeticError) as exc:
                    cache[key] = "failed", {}, str(exc), {}
            status, predicted, warning, coverage = cache[key]
        for quantity, measured in zip(("prop_CT", "prop_CP", "eta"), [ct, cp, *eff]):
            value = predicted.get(quantity)
            delta = value - measured if value is not None else None
            rows.append(dict(sample=i, rpm=speed, collective_deg=case.collective_deg, J=advance,
                             axial_m_s=axial, quantity=quantity, measured=measured, predicted=value,
                             error=delta, bias_pct=100*delta/abs(measured) if measured and delta is not None else None,
                             uncertainty=None, within_band=None, status=status, warnings=warning,
                             flagged_sections=coverage.get("flagged"), flagged_thrust_share=coverage.get("thrust_share"),
                             flagged_torque_share=coverage.get("torque_share"),
                             section_limits=" | ".join(coverage.get("reasons", {}))))
    return dict(schema="vortex.propbench/1", version=__version__, case=case.data(), source=source,
                sha256=hashlib.sha256(text.encode()).hexdigest(), solves=len(cache), rows=rows,
                convention="n in rev/s, D in m. CT=T/(rho n^2 D^4), CP=P/(rho n^3 D^5), J=V/(nD)",
                statistics=statistics_for(rows, ("prop_CT", "prop_CP", "eta")))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    origin = p.add_mutually_exclusive_group(required=True)
    origin.add_argument("--geometry", type=Path, help="r/R c/R beta table")
    origin.add_argument("--case", type=Path, help="existing Vortex case")
    p.add_argument("--diameter-m", type=float)
    p.add_argument("--blades", type=int)
    p.add_argument("--cells", type=int)
    p.add_argument("--rpm", type=float, help="required only for a J CT CP eta table")
    p.add_argument("measurements", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        if args.geometry:
            case = geometry(args.geometry.read_bytes().decode(), args.diameter_m, args.blades,
                            name=args.geometry.stem, cells=12 if args.cells is None else args.cells)
        else:
            if args.blades is not None or args.diameter_m is not None:
                raise ValueError("Existing case supplies diameter and blade count")
            case = Case.read(args.case)
            if args.cells is not None:
                case = replace(case, cells_per_radius=args.cells)
        report = compare(case, args.measurements.read_bytes().decode(), args.measurements.name, args.rpm)
        first = report["rows"][0]
        case = replace(case, rpm=first["rpm"], axial_m_s=first["axial_m_s"])
        args.out.mkdir(parents=True)
        for name, obj in (("case.json", case.data()), ("comparison.json", report)):
            (args.out/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        (args.out/"residuals.csv").write_text(csv_text(report["rows"]), encoding="utf-8", newline="")
        print(report["solves"], "solves.", json.dumps(report["statistics"]))
        return 2 if any(r["status"] in ("failed", "unsettled") for r in report["rows"]) else 0
    except (OSError, ArithmeticError, ValueError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
