"""Replay measured cyclic controls with a selected inflow and flap model."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from .case import Case, number
from .flight import analyze
from . import motion
from .measure import statistics_for
from .output import csv_text

CONTROLS = ["rpm","speed_m_s","tilt_deg","collective_deg","cos_deg","sin_deg"]
HEADER = ["point",*CONTROLS,"quantity","measured","uncertainty","azimuth_deg"]
HUB = ("CT","CT_per_sigma","thrust_N","shaft_power_W","torque_Nm","Mx_Nm","My_Nm")
BLADE = {"blade_thrust_N":"thrust_N","root_flap_Nm":"root_flap_Nm","root_edge_Nm":"root_edge_Nm"}
BLADE.update({k:k for k in ("flap_deg","tip_induced_m_s","hinge_flap_Nm")})


def _records(text):
    if not isinstance(text,str) or len(text)>500000:
        raise ValueError("Choose forward-flight data under 500 kB")
    stream = csv.reader(io.StringIO(text.lstrip("\ufeff")),strict=True)
    try:
        if next(stream,[]) != HEADER:
            raise ValueError("Expected "+",".join(HEADER))
        rows = list(stream)
    except csv.Error as exc:
        raise ValueError("Invalid flight CSV") from exc
    if not 1 <= len(rows) <= 4096:
        raise ValueError("Supply 1-4096 observations")
    inputs, parsed = {}, []
    for i,row in enumerate(rows,2):
        if len(row)!=len(HEADER):
            raise ValueError(f"Check flight data line {i}")
        r = dict(zip(HEADER,map(str.strip,row)))
        for key in CONTROLS + ["measured","uncertainty","azimuth_deg"]:
            r[key] = None if key in ("uncertainty","azimuth_deg") and r[key]=="" else number(float(r[key]),key)
        quantity = r["quantity"]
        point = r["point"]
        condition = tuple(r[k] for k in CONTROLS)
        if not point or inputs.setdefault(point,condition)!=condition or len(inputs)>64:
            raise ValueError("Use up to 64 labeled points with consistent controls per point")
        if quantity not in HUB and quantity not in BLADE:
            raise ValueError("Unsupported measured channel "+quantity)
        if ((quantity in BLADE)!=(r["azimuth_deg"] is not None)
                or (r["azimuth_deg"] is not None and not 0<=r["azimuth_deg"]<=360)):
            raise ValueError("Only blade channels require azimuth in 0-360 degrees")
        if r["uncertainty"] is not None and r["uncertainty"]<=0:
            raise ValueError("Use a positive absolute uncertainty or leave blank")
        if r["speed_m_s"]<0 or not 0<=r["tilt_deg"]<=90:
            raise ValueError("Use nonnegative speed and 0-90 degree forward tilt")
        parsed.append(r)
    return parsed


def _replay(case,r,samples,model=None):
    angle = math.radians(r["tilt_deg"])
    c = replace(case,rpm=r["rpm"],collective_deg=r["collective_deg"],
                axial_m_s=r["speed_m_s"]*math.sin(angle))
    report = analyze(c,r["speed_m_s"]*math.cos(angle),samples=samples,
                     cos_deg=r["cos_deg"],sin_deg=r["sin_deg"],model=model)
    s = report["summary"]
    s["freestream_advance_ratio"] = r["speed_m_s"]/c.tip_speed
    s["CT"] = s["thrust_N"]/(c.density_kg_m3*math.pi*c.radius_m**2*c.tip_speed**2)
    chords = {row[1] for row in c.sections}
    if len(chords)==1:
        s["CT_per_sigma"] = s["CT"]*math.pi*c.radius_m/(c.blade_count*chords.pop())
    return report


def _solve(case, row, samples, model):
    try:
        report = _replay(case,row,samples,model)
    except (ValueError,ArithmeticError) as exc:
        return dict(status="failed",warnings=[str(exc)]), None
    s = report["summary"]
    limited = s["limited_samples"] or s["low_confidence_samples"]
    return dict(status="review" if limited else "compared",summary=s,
                warnings=report["warnings"]), report["azimuth"]


def _prediction(row,point,traces):
    key = row["quantity"]
    if point["status"]=="failed":
        return None
    if key in BLADE:
        return float(np.interp(row["azimuth_deg"],[v["azimuth_deg"] for v in traces],
                               [v[BLADE[key]] for v in traces],period=360))
    if key not in point["summary"]:
        raise ValueError("CT_per_sigma requires a rectangular planform")
    return point["summary"][key]


def _control_check(case, rows, samples, error_deg,model):
    """Replay independent pitch perturbations once per condition, shared by all channels."""
    controls = ("collective_deg","cos_deg","sin_deg")
    corners = []
    for offsets in product((-error_deg,error_deg),repeat=3):
        pitch = {k:rows[0][k]+d for k,d in zip(controls,offsets)}
        point,traces = _solve(case,{**rows[0],**pitch},samples,model)
        corners.append(dict(**pitch,status=point["status"],warnings=point["warnings"]))
        for r in rows:
            value = _prediction(r,point,traces)
            if point["status"]=="compared":
                r["corner_count"] += 1
                if r["corner_min"] is None or value<r["corner_min"]:
                    r["corner_min"] = value
                if r["corner_max"] is None or value>r["corner_max"]:
                    r["corner_max"] = value
    return corners


def compare(case,text,source,samples=144,*,control_error_deg=0.,model=None,observations=None):
    model = motion.settings(model)
    if not isinstance(source,str) or not source.strip() or len(source)>300:
        raise ValueError("Supply a source name up to 300 characters")
    rows = _records(text)
    control_error_deg = number(control_error_deg,"Control error")
    if not 0 <= control_error_deg <= 60:
        raise ValueError("Choose a control error from 0 to 60 degrees")
    if len(case.stages())!=1 or type(samples) is not int or not 24<=samples<=720 or samples%4:
        raise ValueError("Use one rotor and 24-720 samples in increments of four")
    groups,points = {},{}
    for r in rows:
        groups.setdefault(r["point"],[]).append(r)
    fitted = None
    if observations is not None:
        from .observations import fit
        fitted = fit(observations,groups,model)
    for label,group in groups.items():
        local = fitted["fits"][label]["model"] if fitted else model
        if local["flap_deg"] is not None and any(r["quantity"]=="flap_deg" for r in group):
            raise ValueError("Do not score prescribed flap against flap observations")
        point,traces = _solve(case,group[0],samples,local)
        points[label] = point
        for r in group:
            predicted = _prediction(r,point,traces)
            error = None if predicted is None else predicted-r["measured"]
            within = None if error is None or r["uncertainty"] is None else abs(error)<=r["uncertainty"]
            r.update(status=point["status"],predicted=predicted,error=error,within_band=within,
                     bias_pct=100*error/abs(r["measured"]) if error is not None and r["measured"] else None,
                     warnings=" | ".join(point["warnings"]))
            if control_error_deg:
                r.update(control_error_deg=control_error_deg,corner_count=0,corner_min=None,corner_max=None)
        if control_error_deg:
            point["control_corners"] = (_control_check(case,group,samples,control_error_deg,local)
                                        if point["status"]=="compared" else [])
    return dict(schema="vortex.forward/1",case=case.data(),source=source,samples=samples,
                control_error_deg=control_error_deg,observations=fitted,motion=model,
                convention=("Point-specific observations" if fitted else model["inflow"].title()+" inflow")+
                           " · Recorded pitch schedule · Positive tilt into the disk",
                sha256=hashlib.sha256(text.encode()).hexdigest(),points=points,rows=rows,
                statistics=statistics_for(rows,(*HUB,*BLADE)),
                scope="Prescribed controls and aerodynamic moments. Hinge reactions and vehicle trim excluded.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",type=Path)
    p.add_argument("data",type=Path)
    p.add_argument("--samples",type=int,default=144)
    p.add_argument("--cells",type=int)
    motion.arguments(p)
    p.add_argument("--observations",type=Path,help="Independent flap or disk inflow measurements by point")
    p.add_argument("--control-error-deg",type=float,default=0.,
                   help="replay all eight +/- pitch combinations on compared conditions")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    try:
        c=Case.read(args.case)
        if args.cells is not None:
            c=replace(c,cells_per_radius=args.cells)
        r=compare(c,args.data.read_bytes().decode(),args.data.name,args.samples,
                  control_error_deg=args.control_error_deg,model=motion.options(args),
                  observations=args.observations.read_text(encoding="utf-8") if args.observations else None)
        args.out.mkdir(parents=True)
        (args.out/"forward.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        (args.out/"residuals.csv").write_text(csv_text(r["rows"]),encoding="utf-8",newline="")
        print(json.dumps(r["statistics"]))
        for label,point in r["points"].items():
            if point["status"]!="compared":
                print(label,point["status"]," ".join(point["warnings"]))
        return 2 if any(x["status"]=="failed" for x in r["rows"]) else 0
    except (ValueError,ArithmeticError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    raise SystemExit(main())
