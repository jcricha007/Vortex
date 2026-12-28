"""Compute geometry-specific station polars and check the resulting operating points."""
import argparse
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from .case import Case,number
from .output import csv_text
from .polars import HEADER,PolarGrid
from .sectionstudy import coordinates,plan
from .solver import Run
from .study import stats


def predict(provider,xy,reynolds,angles,model,ncrit):
    data = provider.get_aero_from_coordinates(xy,alpha=angles,Re=reynolds,
                                               model_size=model,n_crit=ncrit)
    columns = [np.asarray(data[k],float).ravel() for k in ("CL","CD","analysis_confidence")]
    if any(v.shape!=angles.shape or not np.all(np.isfinite(v)) for v in columns):
        raise ValueError("Incomplete or invalid NeuralFoil output")
    cl,cd,confidence = columns
    if np.any(cd<0) or np.any((confidence<0)|(confidence>1)) or np.any(abs(cl)>10):
        raise ValueError("Invalid drag, lift or analysis confidence")
    return cl,cd,confidence


def build(provider,katana,request,models=("medium","small"),ncrit=9.,limits=None):
    if len(models)!=2 or models[0]==models[1] or not 0<number(ncrit,"Ncrit")<=20:
        raise ValueError("Choose two different networks and a positive Ncrit up to 20")
    levels = request["requested_Re"]
    angles = request["requested_alpha_deg"]
    if limits is not None:
        lo,hi = limits
        if not -90<=lo<=angles[0]<angles[-1]<=hi<=90:
            raise ValueError("Choose integer incidence bounds covering the entire request within ±90°")
        angles = list(range(lo,hi+1))
    if len(levels)*len(angles)*len(request["sections"])>32768:
        raise ValueError("Split the request into smaller envelopes")
    re,alpha = (v.ravel() for v in np.meshgrid(levels,angles,indexing="ij"))
    rows,checks,profiles = [],[],[]
    for s in request["sections"]:
        text = coordinates(katana,s)
        xy = np.loadtxt(io.StringIO(text),skiprows=1)
        cl,cd,q = predict(provider,xy,re,alpha,models[0],ncrit)
        l2,d2,q2 = predict(provider,xy,re,alpha,models[1],ncrit)
        profiles.append(dict(station=s["index"],profile_sha256=s["sha256"],
                             normalized_sha256=hashlib.sha256(text.encode()).hexdigest(),
                             min_confidence=float(np.minimum(q,q2).min()),
                             max_cl_difference=float(abs(cl-l2).max()),
                             max_cd_difference=float(abs(cd-d2).max())))
        for i in range(len(re)):
            values = (s["radius"],float(re[i]),0.,float(alpha[i]),float(cl[i]),float(cd[i]),
                      float(min(q[i],q2[i])))
            rows.append(values)
            checks.append(dict(station=s["index"],**dict(zip(HEADER+["confidence"],values)),
                               primary_confidence=float(q[i]),check_cl=float(l2[i]),
                               check_cd=float(d2[i]),check_confidence=float(q2[i]),
                               requested=bool(alpha[i] in request["requested_alpha_deg"])))
    label = (f"Computed | NeuralFoil {provider.__version__} {models[0]} checked with {models[1]} "
             f"Ncrit {ncrit:g} | geometry {request['geometry_hash']}")
    grid = PolarGrid(dict(source=label,rows=rows)).data
    return dict(schema="vortex.section-model/1",grid=grid,request=request,profiles=profiles,
                models=list(models),ncrit=ncrit,version=provider.__version__,
                low_confidence=sum(r["confidence"]<.8 for r in checks),
                scope="Computed at Mach zero. Confidence reflects solver behavior, not experimental accuracy."),checks


def attach(case,report):
    receipt = report["request"]
    if ("Initial CAD pose "+receipt["pose_hash"] not in case.source_notes
            or not any(n.startswith("KATANA ") and n.endswith(" "+receipt["geometry_hash"]) for n in case.source_notes)
            or len(case.sections)!=len(receipt["sections"])
            or not np.allclose([r for r,_,_ in case.sections],[s["radius"] for s in receipt["sections"]])):
        raise ValueError("Unmatched station set or KATANA pose")
    return replace(case,polar=None,zero_lift_deg=None,polar_grid=report["grid"],
                   source_notes=[*case.source_notes,"Computed station polar. Confirm with measured profiles."])


def replay(case,original):
    c = replace(case,wake_enabled=False)
    r = Run(c).solve()
    summary = stats(r,c,{})
    rings = r["stages"][0]["rings"]
    reverse = [x for x,v in zip(rings["r_over_R"],rings["axial_m_s"],strict=True) if v<0]
    return dict(rpm=c.rpm,axial_m_s=c.axial_m_s,original_thrust_N=original["thrust_N"],
                thrust_N=summary["thrust_N"],original_power_W=original["shaft_power_W"],
                power_W=summary["power_W"],status=summary["status"],reason=summary["reason"],
                limited_strips=sum(map(bool,rings["polar_limited"])),reversed_strips=len(reverse),
                first_reverse_r_R=min(reverse,default=None),last_reverse_r_R=max(reverse,default=None),
                min_Re=min(rings["Re"]),max_Re=max(rings["Re"]),
                min_confidence=float(min(rings["polar_confidence"])),
                min_alpha_deg=float(min(rings["alpha_deg"])),max_alpha_deg=float(max(rings["alpha_deg"])))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("katana",type=Path)
    p.add_argument("runs",nargs="+",type=Path)
    p.add_argument("--models",nargs=2,default=["medium","small"])
    p.add_argument("--ncrit",type=float,default=9.)
    p.add_argument("--alpha",type=int,nargs=2)
    p.add_argument("--replay",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        import neuralfoil as nf
        if args.out.exists():
            raise ValueError("Choose a new output folder")
        base,req = plan(args.katana,args.runs)
        report,checks = build(nf,args.katana,req,args.models,args.ncrit,args.alpha)
        case = attach(base,report)
        args.out.mkdir(parents=True)
        keys = HEADER+["confidence"]
        for name,rows in (("models",checks),("grid",[{k:r[k] for k in keys} for r in checks])):
            (args.out/(name+".csv")).write_text(csv_text(rows),encoding="utf-8",newline="")
        for name,value in (("model",report),("case",case.data())):
            (args.out/(name+".json")).write_text(json.dumps(value,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(len(checks),"computed rows,",report["low_confidence"],"below 0.8 confidence",flush=True)
        if args.replay:
            trials = []
            for path in args.runs:
                original = json.loads((path/"summary.json").read_bytes())["summary"]
                c = attach(Case.read(path/"case.json"),report)
                trials.append(replay(c,original))
                print(trials[-1],flush=True)
            (args.out/"replay.csv").write_text(csv_text(trials),encoding="utf-8",newline="")
    except (OSError,ValueError,ArithmeticError,TypeError,KeyError,ImportError,RuntimeError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
