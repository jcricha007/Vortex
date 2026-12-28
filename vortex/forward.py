"""Replay measured cyclic controls in the rigid uniform-inflow model."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from .case import Case, number
from .flight import analyze
from .measure import statistics_for
from .output import csv_text

CONTROLS = ["rpm","speed_m_s","tilt_deg","collective_deg","cos_deg","sin_deg"]
HEADER = ["point",*CONTROLS,"quantity","measured","uncertainty","azimuth_deg"]
HUB = ("CT","CT_per_sigma","thrust_N","shaft_power_W","torque_Nm","Mx_Nm","My_Nm")
BLADE = {"blade_thrust_N":"thrust_N","root_flap_Nm":"root_flap_Nm","root_edge_Nm":"root_edge_Nm"}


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


def _replay(case,r,samples):
    angle = math.radians(r["tilt_deg"])
    c = replace(case,rpm=r["rpm"],collective_deg=r["collective_deg"],
                axial_m_s=r["speed_m_s"]*math.sin(angle))
    report = analyze(c,r["speed_m_s"]*math.cos(angle),samples=samples,
                     cos_deg=r["cos_deg"],sin_deg=r["sin_deg"])
    s = report["summary"]
    s["CT"] = s["thrust_N"]/(c.density_kg_m3*math.pi*c.radius_m**2*c.tip_speed**2)
    chords = {row[1] for row in c.sections}
    if len(chords)==1:
        s["CT_per_sigma"] = s["CT"]*math.pi*c.radius_m/(c.blade_count*chords.pop())
    return report


def compare(case,text,source,samples=144):
    if not isinstance(source,str) or not source.strip() or len(source)>300:
        raise ValueError("Supply a source name up to 300 characters")
    rows = _records(text)
    if len(case.stages())!=1 or type(samples) is not int or not 24<=samples<=720 or samples%4:
        raise ValueError("Use one rotor and 24-720 samples in increments of four")
    cache,points = {},{}
    for r in rows:
        label, key = r["point"],r["quantity"]
        if label not in cache:
            try:
                result = _replay(case,r,samples)
                s = result["summary"]
                limited = s["limited_samples"] or s["low_confidence_samples"]
                points[label] = dict(status="review" if limited else "compared",
                                     summary=s,warnings=result["warnings"])
                cache[label] = result["azimuth"]
            except (ValueError,ArithmeticError) as exc:
                points[label] = dict(status="failed",warnings=[str(exc)])
                cache[label] = None
        point = points[label]
        state = point["status"]
        predicted, error, within = None,None,None
        if state!="failed":
            if key in BLADE:
                traces = cache[label]
                predicted = float(np.interp(r["azimuth_deg"],[v["azimuth_deg"] for v in traces],
                                             [v[BLADE[key]] for v in traces],period=360))
            elif key in point["summary"]:
                predicted = point["summary"][key]
            else:
                raise ValueError("CT_per_sigma requires a rectangular planform")
            error = predicted-r["measured"]
            if r["uncertainty"] is not None:
                within = abs(error)<=r["uncertainty"]
        r.update(status=state,predicted=predicted,error=error,within_band=within,
                 bias_pct=100*error/abs(r["measured"]) if error is not None and r["measured"] else None,
                 warnings=" | ".join(point["warnings"]))
    return dict(schema="vortex.forward/1",case=case.data(),source=source,samples=samples,
                convention="Uniform inflow · Recorded pitch schedule · Positive tilt into the disk",
                sha256=hashlib.sha256(text.encode()).hexdigest(),points=points,rows=rows,
                statistics=statistics_for(rows,(*HUB,*BLADE)),
                scope="Prescribed controls. Uniform inflow, rigid blades. No vehicle trim or flapping.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",type=Path)
    p.add_argument("data",type=Path)
    p.add_argument("--samples",type=int,default=144)
    p.add_argument("--cells",type=int)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    try:
        c=Case.read(args.case)
        if args.cells is not None:
            c=replace(c,cells_per_radius=args.cells)
        r=compare(c,args.data.read_bytes().decode(),args.data.name,args.samples)
        args.out.mkdir(parents=True)
        (args.out/"forward.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        (args.out/"residuals.csv").write_text(csv_text(r["rows"]),encoding="utf-8",newline="")
        print(json.dumps(r["statistics"]))
        return 2 if any(x["status"]=="failed" for x in r["rows"]) else 0
    except (ValueError,ArithmeticError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    raise SystemExit(main())
