"""Compare sparse section measurements or reduce repeated lift/drag balance readings."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import statistics

import numpy as np

from .case import Case, number
from .output import csv_text
from .polars import Sections
from .sectionstudy import COLUMNS

BALANCE = ["run",*COLUMNS[:4],"chord_m","span_m","speed_m_s","density_kg_m3",
           "viscosity_m2_s","lift_N","drag_N","tare_lift_N","tare_drag_N"]
REFERENCE = ["reference","reynolds","alpha_deg","channel","value","method"]


def balance_template(request):
    blank = dict.fromkeys(BALANCE,"")
    return csv_text([dict(blank,station=s["index"],profile_sha256=s["sha256"],reynolds=re,alpha_deg=a)
                     for s in request["sections"] for re in request["requested_Re"]
                     for a in request["requested_alpha_deg"]])


def _read(text,header):
    if not isinstance(text,str) or len(text)>8_000_000:
        raise ValueError("Choose a section test file below 8 MB")
    reader = csv.reader(io.StringIO(text.lstrip("\ufeff")),strict=True)
    if next(reader,None)!=header:
        raise ValueError("Expected "+",".join(header))
    count = 0
    for count,row in enumerate(reader,1):
        if count>65536 or len(row)!=len(header) or not all(v.strip() for v in row):
            raise ValueError(f"Check the section test at line {reader.line_num}")
        yield dict(zip(header,map(str.strip,row)))
    if not count:
        raise ValueError("No measurements supplied")


def _digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def compare(case,span,text):
    """Evaluate only the reported quantity. Never manufacture a rectangular polar."""
    if len(case.stages())!=1 or not case.root<=number(span,"r/R")<=1:
        raise ValueError("Choose one active station on an isolated rotor")
    chord = float(np.interp(span,*np.array(case.sections).T[:2]))
    model = Sections(case)
    rows = []
    for r in _read(text,REFERENCE):
        level,angle,value = [number(float(r[k]),k) for k in ("reynolds","alpha_deg","value")]
        key = r["channel"]
        if (key not in ("cl","cd") or r["method"] not in ("reported","plot")
                or not 1<=level<=1e9 or abs(angle)>180 or abs(value)>10 or (key=="cd" and value<0)):
            raise ValueError("Check reference, Reynolds number, angle and measured quantity")
        speed = level*case.viscosity_m2_s/chord
        cl,cd,limited,confidence = model.evaluate(span,chord,speed,math.radians(angle))
        valid = not limited and not 0<=confidence<.8
        pred = float(cl if key=="cl" else cd) if valid else None
        rows.append(dict(reference=r["reference"],method=r["method"],reynolds=level,
                         alpha_deg=angle,channel=key,measured=value,predicted=pred,
                         error=pred-value if valid else None,status="compared" if valid else "review"))
    return dict(schema="vortex.sparse-section/1",case=case.data(),radius_fraction=span,
                input_sha256=_digest(text),rows=rows,
                scope="Reference profile only. Geometry equivalence and tunnel Mach are unverified.")


def reduce_balance(request,text,source,max_re_error_pct=2.):
    """Reduce wind-axis balance readings into target bins for a KATANA station request."""
    if request.get("schema")!="vortex.section-study/1" or not isinstance(source,str) or not source.strip():
        raise ValueError("Supply a station request and identify the test source")
    tol = number(max_re_error_pct,"Reynolds mismatch allowance")
    if not 0<=tol<100:
        raise ValueError("Use 0 to below 100 percent Reynolds mismatch")
    sections = {s["index"]:s["sha256"] for s in request["sections"]}
    groups,seen,dimensions = {},set(),{}
    for row in _read(text,BALANCE):
        if row["run"] in seen:
            raise ValueError("Each balance reading needs a unique run ID")
        seen.add(row["run"])
        j = int(row["station"])
        if sections.get(j)!=row["profile_sha256"]:
            raise ValueError("The test profile differs from this station request")
        re,alpha,c,b,v,rho,nu,lift,drag,tare_l,tare_d = (
            number(float(row[k]),k) for k in BALANCE[3:])
        if min(c,b,v,rho,nu)<=0 or not 1<=re<=1e9 or abs(alpha)>180:
            raise ValueError("Check coupon dimensions, flow properties, angle and Reynolds target")
        if dimensions.setdefault(j,(c,b))!=(c,b):
            raise ValueError("Keep the test coupon dimensions fixed per station")
        actual = c*v/nu
        if abs(actual-re)>tol/100*re+1e-10:
            raise ValueError(f"Run {row['run']} misses its Reynolds target")
        force = .5*rho*v*v*c*b
        cl,cd = (lift-tare_l)/force,(drag-tare_d)/force
        if not math.isfinite(force) or not abs(cl)<=10 or not 0<=cd<=10:
            raise ValueError("Check force units, wind axes and balance tares")
        groups.setdefault((j,re,alpha),[]).append((actual,cl,cd))
    polars,details = [],[]
    for (j,re,alpha),samples in sorted(groups.items()):
        observed,cl,cd = zip(*samples)
        result = dict(station=j,profile_sha256=sections[j],reynolds=re,alpha_deg=alpha,
                      cl=statistics.mean(cl),cd=statistics.mean(cd))
        polars.append(result)
        details.append(dict(**result,count=len(samples),min_Re=min(observed),max_Re=max(observed),
                            cl_sd=statistics.stdev(cl) if len(cl)>1 else None,
                            cd_sd=statistics.stdev(cd) if len(cd)>1 else None))
    expected = {(j,re,a) for j in sections for re in request["requested_Re"]
                for a in request["requested_alpha_deg"]}
    return dict(schema="vortex.balance-data/1",source=source,geometry_hash=request["geometry_hash"],
                input_sha256=_digest(text),max_re_error_pct=tol,polars=polars,repeatability=details,
                missing=[list(k) for k in sorted(expected-groups.keys())],
                scope="Tare-corrected wind axes. Scatter is repeatability only. No tunnel corrections applied.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode",required=True)
    reference = sub.add_parser("compare")
    reference.add_argument("case",type=Path)
    reference.add_argument("--span",type=float,required=True)
    balance = sub.add_parser("reduce")
    balance.add_argument("request",type=Path)
    balance.add_argument("--source",required=True)
    balance.add_argument("--max-re-error-pct",type=float,default=2.)
    for command in [reference,balance]:
        command.add_argument("data",type=Path)
        command.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        text = args.data.read_bytes().decode("utf-8-sig")
        if args.mode=="compare":
            result = compare(Case.read(args.case),args.span,text)
            tables = {"comparison":result["rows"]}
        else:
            result = reduce_balance(json.loads(args.request.read_text(encoding="utf-8-sig")),
                                    text,args.source,args.max_re_error_pct)
            tables = {k:result[k] for k in ("polars","repeatability")}
            print(len(result["missing"]),"unfilled request points")
        args.out.mkdir(parents=True)
        for name,table in tables.items():
            (args.out/(name+".csv")).write_text(csv_text(table),encoding="utf-8",newline="\n")
        (args.out/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    except (ValueError,OSError,KeyError,TypeError,ArithmeticError,csv.Error) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
