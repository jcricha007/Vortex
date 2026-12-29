"""Compare single-shaft torque, tare and mechanical power with a steady solution."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
import json
import math
from pathlib import Path

from .case import Case, number
from .measure import ROTOR, CONDITIONS, statistics_for
from .output import csv_text
from .solver import Run
from .study import stats

FIELDS = ("run", *ROTOR, *CONDITIONS, "raw_Nm", "tare_Nm", "net_band_Nm", "rpm_band",
          "dyno_W", "dyno_band_W")
QUANTITIES = ("torque_Nm", "derived_W", "dyno_W")


def plan(case, text):
    if len(case.stages()) != 1:
        raise ValueError("Use a single rotor. Net torque cannot determine coaxial shaft power.")
    if not isinstance(text, str) or len(text) > 1000000:
        raise ValueError("Supply a shaft CSV up to 1 MB")
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")), strict=True)
    if tuple(reader.fieldnames or ()) != FIELDS:
        raise ValueError("Expected " + ",".join(FIELDS))
    runs = {}
    for row in reader:
        tag = row["run"].strip()
        if (not tag or tag in runs or len(tag)>80 or None in row or None in row.values()
                or len(runs)>=250):
            raise ValueError("Use 1–250 unique run IDs and complete shaft rows")
        v = {k:number(float(row[k]), k) for k in FIELDS[1:] if row[k].strip()}
        if (set(FIELDS[1:-2])-v.keys() or ("dyno_W" in v)!=("dyno_band_W" in v)
                or min(v["net_band_Nm"],v["rpm_band"],v.get("dyno_band_W",0))<0
                or v["rpm"]<=v["rpm_band"]):
            raise ValueError("Supply nonnegative absolute bands and both optional dynamometer fields together")
        if any(not math.isclose(v[k], getattr(case,k), rel_tol=1e-10) for k in ROTOR):
            raise ValueError("Rotor geometry or shaft hand differs")
        point = {k:v[k] for k in CONDITIONS}
        rotor = replace(case, **point, wake_enabled=False)
        q = v["raw_Nm"] - v["tare_Nm"]
        omega = rotor.rotation*rotor.omega
        p = omega*q
        corners = [t*math.pi*n*rotor.rotation/30 for t in (q-v["net_band_Nm"],q+v["net_band_Nm"])
                   for n in (v["rpm"]-v["rpm_band"], v["rpm"]+v["rpm_band"])]
        issues = []
        if min(corners)<=0:
            issues.append("Shaft input band includes nonpropulsive operation")
        if "dyno_W" in v:
            low, high = v["dyno_W"]-v["dyno_band_W"], v["dyno_W"]+v["dyno_band_W"]
            if high<min(corners) or low>max(corners):
                issues.append("Mechanical power and torque bands do not overlap")
            if low<=0:
                issues.append("Dynamometer band includes nonpropulsive operation")
        v.update(torque_Nm=q, derived_W=p, derived_lo_W=min(corners), derived_hi_W=max(corners))
        runs[tag] = (point, v, issues)
    if not runs:
        raise ValueError("Supply at least one shaft record")
    return runs


def compare(case, text, source, emit=None):
    if not isinstance(source,str) or not 1<=len(source.strip())<=300:
        raise ValueError("Identify the test source")
    records = plan(case, text)
    rows, cache = [], {}
    for index, (tag, (point, v, issues)) in enumerate(records.items(),1):
        key = tuple(point.values())

        def progress(step, _):
            if emit:
                emit(point=index, total=len(records), step=step)

        progress(0, None)
        if key not in cache:
            operating = replace(case, **point, wake_enabled=False)
            try:
                check = stats(Run(operating).solve(progress), operating, {})
                cache[key] = check["status"], check, [check["reason"], check["warnings"]]
            except (ValueError, ArithmeticError) as exc:
                cache[key] = "failed", {}, [str(exc)]
        status, check, messages = cache[key]
        if status == "eligible":
            status = "review" if issues else "compared"
        for name in QUANTITIES:
            if name not in v:
                continue
            actual = v[name]
            if name == "derived_W":
                lo, hi = v["derived_lo_W"], v["derived_hi_W"]
            else:
                band = v["net_band_Nm" if name=="torque_Nm" else "dyno_band_W"]
                lo, hi = actual-band, actual+band
            value = check.get("torque_Nm" if name=="torque_Nm" else "power_W")
            if status in ("unsettled","failed"):
                value = None
            delta = None if value is None else value-actual
            rows.append(dict(sample=index, run=tag, **point, raw_Nm=v["raw_Nm"], tare_Nm=v["tare_Nm"],
                             quantity=name, measured=actual, predicted=value, error=delta,
                             bias_pct=100*delta/abs(actual) if actual and delta is not None else None,
                             lower=lo, upper=hi, uncertainty=(hi-lo)/2 if name!="derived_W" else None,
                             within_band=lo<=value<=hi if status=="compared" else None,
                             status=status, warnings=" | ".join(filter(None,issues+messages))))
    return dict(schema="vortex.shaft/1", case=case.data(), rows=rows, solves=len(cache),
                statistics=statistics_for(rows,QUANTITIES), source=source,
                sha256=hashlib.sha256(text.encode()).hexdigest(),
                convention="Signed drive torque after tare. Derived W uses the same reading. "
                           "Dyno W requires separate mechanical measurements. Bands are absolute.")


def equivalent(cp, rpm, case):
    """UIUC propeller conventions at reference density. One physical observation."""
    n = rpm/60
    power = cp*case.density_kg_m3*n**3*(2*case.radius_m)**5
    return dict(prop_CQ=cp/(2*math.pi), shaft_W=power,
                signed_Nm=case.rotation*power/(2*math.pi*n))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("csv", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose a new output folder")
        raw = args.csv.read_bytes()
        report = compare(Case.read(args.case), raw.decode("utf8"), args.csv.name)
        args.out.mkdir(parents=True)
        (args.out/"input.csv").write_bytes(raw)
        (args.out/"shaft.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
        (args.out/"residuals.csv").write_text(csv_text(report["rows"]),encoding="utf8",newline="")
        print(json.dumps(report["statistics"]))
        return 2 if any(r["status"]!="compared" for r in report["rows"]) else 0
    except (ValueError, OSError, ArithmeticError, csv.Error) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
