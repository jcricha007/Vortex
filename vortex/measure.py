"""Compare converged steady predictions with independently supplied rotor measurements."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from .case import Case, number
from .output import csv_text
from .solver import Run
from . import __version__

EXAMPLES = Path(__file__).resolve().parents[1]/"examples"
HOVER = EXAMPLES/"hover-measured.csv"
CONDITIONS = ("rpm", "collective_deg", "axial_m_s", "density_kg_m3")
ROTOR = ("radius_m", "blade_count", "rotation")
PAIR = ("spacing_R", "secondary_blades", "secondary_rotation", "secondary_rpm", "secondary_collective_deg")
QUANTITIES = ("CT", "CQ", "CP", "thrust_N", "torque_Nm", "shaft_power_W")


def plan(case, text):
    if not isinstance(text, str):
        raise ValueError("Expected measurement CSV text")
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")), strict=True)
    columns = reader.fieldnames or []
    paired = len(case.stages()) == 2
    fields = {*ROTOR, *CONDITIONS, "quantity", "measured", "uncertainty"}
    if paired:
        fields.update(PAIR)
    if set(columns) != fields or len(columns) != len(fields):
        raise ValueError("Expected unique measurement columns: " + ", ".join(sorted(fields)))
    entries = []
    for line in reader:
        if None in line or None in line.values() or line["quantity"] not in QUANTITIES:
            raise ValueError(f"Invalid columns or quantity on measurement line {reader.line_num}")
        raw = {k:number(float(v), k) for k,v in line.items()
               if k != "quantity" and (k != "uncertainty" or v.strip())}
        if raw.get("uncertainty", 0) < 0:
            raise ValueError("Use absolute non-negative uncertainty")
        if any(not math.isclose(raw[k], getattr(case,k), rel_tol=1e-10) for k in ROTOR):
            raise ValueError(f"Rotor size, count or hand differs on line {reader.line_num}")
        args = {k:raw[k] for k in CONDITIONS}
        if paired:
            lower = case.secondary_case()
            if (not math.isclose(raw["spacing_R"], case.secondary["spacing_R"], rel_tol=1e-10)
                    or raw["secondary_blades"] != lower.blade_count
                    or raw["secondary_rotation"] != lower.rotation):
                raise ValueError("Measured lower stage does not match this pair")
            second = dict(case.secondary, rpm=raw["secondary_rpm"],
                          collective_deg=raw["secondary_collective_deg"])
            second.pop("rpm_ratio", None)
            args["secondary"] = second
        # Validate every row before the first solve without retaining a dense
        # normalized polar grid for each measurement.
        replace(case, **args, wake_enabled=False)
        row = {k:raw[k] for k in (*ROTOR, *CONDITIONS, *(PAIR if paired else ()))}
        row.update(quantity=line["quantity"], measured=raw["measured"], uncertainty=raw.get("uncertainty"))
        entries.append((row,args))
        if len(entries) > 1000:
            raise ValueError("Split comparisons above 1000 measurement rows")
    if not entries:
        raise ValueError("No measurements found")
    return entries


def compare(case, text, source, emit=None):
    if not isinstance(source,str) or not source.strip() or len(source)>300:
        raise ValueError("Supply a measurement source up to 300 characters")
    entries = plan(case, text)
    if text.strip().lstrip("\ufeff").splitlines() == HOVER.read_text(encoding="utf-8").strip().splitlines():
        reference = Case.read(EXAMPLES/"hover.json")
        if case.sections != reference.sections or case.root != reference.root:
            raise ValueError("Use the reference hover planform and active root for the NASA data")
        source = "NASA TM-81232, figures 3-5, 1250 rpm. Density is the model assumption."
    # Cache summaries only. Replicate measurements and multiple quantities share the same run.
    cache, rows = {}, []
    for i,(record,args) in enumerate(entries,1):
        key = tuple(record.get(k) for k in (*CONDITIONS,*PAIR))
        def progress(step, _):
            if emit:
                emit(point=i, total=len(entries), step=step)
        progress(0,None)
        if key not in cache:
            try:
                result = Run(replace(case, **args, wake_enabled=False)).solve(progress)
                cache[key] = result["summary"], result["warnings"]
            except (ValueError, ArithmeticError) as exc:
                cache[key] = None, [str(exc)]
        summary, warnings = cache[key]
        row = dict(sample=i, **record, status="failed", predicted=None, error=None,
                   bias_pct=None, within_band=None, warnings=" | ".join(warnings))
        if summary:
            row["status"] = "unsettled"
            if summary["converged"]:
                predicted = summary[row["quantity"]]
                actual, band = row["measured"], row["uncertainty"]
                delta = predicted - actual
                row.update(status="compared", predicted=predicted, error=delta,
                           bias_pct=100*delta/abs(actual) if actual else None,
                           within_band=None if band is None else abs(delta)<=band)
        rows.append(row)
    return dict(schema="vortex.measurements/1", version=__version__, case=case.data(), source=source,
                sha256=hashlib.sha256(text.encode()).hexdigest(), solves=len(cache),
                statistics=statistics_for(rows, QUANTITIES), rows=rows)


def statistics_for(rows, quantities):
    statistics = {}
    for name in quantities:
        valid = [r for r in rows if r["quantity"]==name and r["status"]=="compared"]
        n = len(valid)
        if n:
            errors = [r["error"] for r in valid]
            statistics[name] = dict(count=n, bias=math.fsum(errors)/n,
                                    mae=math.fsum(map(abs,errors))/n,
                                    rmse=math.sqrt(math.fsum(d*d for d in errors)/n),
                                    with_band=sum(r["within_band"] is not None for r in valid),
                                    in_band=sum(r["within_band"] is True for r in valid))
    return statistics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case")
    p.add_argument("csv",type=Path)
    p.add_argument("--source")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        text = args.csv.read_bytes().decode("utf-8")
        report = compare(Case.read(args.case),text,args.source or args.csv.name)
        args.out.mkdir(parents=True)
        (args.out/"measurements.csv").write_bytes(text.encode())
        (args.out/"residuals.csv").write_text(csv_text(report["rows"]), encoding="utf-8", newline="\n")
        (args.out/"comparison.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(report["statistics"]))
        return 2 if any(r["status"]!="compared" for r in report["rows"]) else 0
    except (ValueError, ArithmeticError, csv.Error, OSError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
