"""Screen KATANA sections across Reynolds number, angle and transition assumptions."""
import argparse
from dataclasses import replace
import io
import json
from pathlib import Path

import numpy as np

from .anvil import verify_export
from .case import Case,number
from .output import csv_text
from .polars import PolarGrid
from .reynolds import metrics
from .sectionmodel import attach,build,predict
from .sectionstudy import coordinates,stations
from .sectiontest import compare
from .solver import Run
from .study import stats
from .surface import symmetric_section


OBSERVATIONS = Path(__file__).resolve().parents[1]/"examples"/"naca0012-low-re.csv"


def incidence(bounds,station_count):
    lo,hi = bounds
    if not (type(lo) is type(hi) is int and -90<=lo<=-6 and 16<=hi<=90):
        raise ValueError("Use whole-degree bounds extending the -6 to 16 degree envelope within +/-90")
    count = 2*(hi-lo)+1
    if station_count*31*count>32768:
        raise ValueError("Too many polar rows for this station count and angle range")
    return np.linspace(lo,hi,count).tolist()


def envelope(folder,limits,alpha=(-6,16)):
    base = Case.read(folder/"case.json")
    receipt = verify_export(folder,base)
    lo,hi = (number(x,"Reynolds limit") for x in limits)
    if not 1<=lo<hi<=1e9 or len(base.stages())!=1:
        raise ValueError("Use increasing positive Reynolds bounds and one isolated rotor")
    sections = stations(folder,base,receipt)
    request = dict(schema="vortex.section-study/1",geometry_hash=receipt["geometry_hash"],
                   pose_hash=receipt["cad_pose_hash"],sections=sections,
                   requested_Re=np.geomspace(lo,hi,31).tolist(),
                   requested_alpha_deg=incidence(alpha,len(sections)),
                   scope="Illustrative Reynolds and incidence envelope. No measured data.")
    return base,request


def grids(provider,folder,request,ncrit=9.):
    model,checks = build(provider,folder,request,ncrit=ncrit)
    small = [[*r[:4],s["check_cl"],s["check_cd"],r[-1]]
             for r,s in zip(model["grid"]["rows"],checks,strict=True)]
    alternate = PolarGrid(dict(rows=small,source=model["grid"]["source"].replace(
        "medium checked with small","small checked with medium"))).data
    return model,dict(model,grid=alternate,models=list(reversed(model["models"])))


def sparse_reference(provider,base,ncrit):
    """Independent readings compare a nominal symmetric section only."""
    generic = replace(base,polar=None,polar_grid=None,zero_lift_deg=None)
    report = compare(generic,.81,OBSERVATIONS.read_text(encoding="utf8"))
    rows = report["rows"]
    x,y = symmetric_section(256)
    xy = np.column_stack((np.r_[x,x[0]],np.r_[y,y[0]]))
    re,angles = (np.array([r[k] for r in rows]) for k in ("reynolds","alpha_deg"))
    answers = []
    for name in ("medium","small"):
        cl,cd,q = predict(provider,xy,re,angles,name,ncrit)
        for i,r in enumerate(rows):
            value = float((cl if r["channel"]=="cl" else cd)[i])
            answers.append(dict(reference=r["reference"],method=r["method"],Re=r["reynolds"],
                                alpha_deg=r["alpha_deg"],channel=r["channel"],measured=r["measured"],
                                generic=r["predicted"],model=name,ncrit=ncrit,predicted=value,
                                confidence=float(q[i]),error=value-r["measured"] if q[i]>=.8 else None))
    return answers


def direct(provider,folder,model,rings):
    """Hold span interpolation fixed. Evaluate both Re and incidence at each final strip."""
    table = PolarGrid(model["grid"])
    x = table.axes[0]
    if len(x)<2:
        raise ValueError("Use a span-dependent grid")
    coarse_rows = [r for r in table.data["rows"] if r[1] in model["request"]["requested_Re"][::6]
                   and r[3] in model["request"]["requested_alpha_deg"][::2]]
    coarse = PolarGrid(dict(source=table.data["source"],rows=coarse_rows))
    r,re,a = (np.asarray(rings[k]) for k in ("r_over_R","Re","alpha_deg"))
    fine = table.evaluate(r,re,0.,a)
    old = coarse.evaluate(r,re,0.,a)
    if not np.array_equal(fine[2],old[2]):
        raise ValueError("Unmatched interpolation envelopes")
    j = np.searchsorted(x,r).clip(1,len(x)-1)
    w = (r-x[j-1])/(x[j]-x[j-1])
    exact = np.zeros((3,len(r)))
    for k,section in enumerate(model["request"]["sections"]):
        weight = np.where(j==k,w,np.where(j-1==k,1-w,0.))
        hit = (weight>0)&~fine[2]
        if not hit.any():
            continue
        xy = np.loadtxt(io.StringIO(coordinates(folder,section)),skiprows=1)
        primary,other = model["models"]
        cl,cd,q = predict(provider,xy,re[hit],a[hit],primary,model["ncrit"])
        _,_,q2 = predict(provider,xy,re[hit],a[hit],other,model["ncrit"])
        exact[:,hit] += weight[hit]*np.array([cl,cd,np.minimum(q,q2)])
    rows = []
    for i,span in enumerate(r):
        covered = not fine[2][i]
        item = dict(r_R=float(span),Re=float(re[i]),alpha_deg=float(a[i]),covered=covered,
                    dT_N=rings["dT_N"][i],dQ_Nm=rings["dQ_Nm"][i])
        for k,(name,col) in enumerate((("Cl",0),("Cd",1),("confidence",3))):
            item[name+"_direct"] = float(exact[k,i]) if covered else None
            item[name+"_fine"] = float(fine[col][i])
            item[name+"_coarse"] = float(old[col][i])
        rows.append(item)
    return rows


def calculate(provider,folder,base,model):
    case = attach(base,model)
    result = Run(case).solve()
    screen = stats(result,case,{})
    strips = direct(provider,folder,model,result["rings"])
    checks = metrics(strips)
    status,reason = screen["status"],screen["reason"]
    if checks["missed_low_fine"]:
        if status=="eligible":
            status = "review"
        reason = " | ".join(filter(None,(reason,"Direct query below 0.8 confidence")))
    row = dict(model=model["models"][0],ncrit=model["ncrit"],status=status,reason=reason,
               steps=screen["steps"],rpm=case.rpm,collective_deg=case.collective_deg,
               thrust_N=screen["thrust_N"],power_W=screen["power_W"],
               hash=model["grid"]["sha256"],**checks)
    return case,result,row,strips


def study(provider,folder,out,limits,cells=24):
    original,request = envelope(folder,limits)
    base = replace(original,cells_per_radius=cells,wake_enabled=False,max_steps=15000)
    out.mkdir(parents=True)
    trials,reference = [],[]
    for ncrit in (9.,5.):
        reference.extend(sparse_reference(provider,base,ncrit))
        for model in grids(provider,folder,request,ncrit):
            case,_,row,queries = calculate(provider,folder,base,model)
            trials.append(dict(summary=row,queries=queries))
            if ncrit==9. and row["model"]=="medium":
                (out/"case.json").write_text(json.dumps(case.data(),allow_nan=False),encoding="utf8")
            print(row["model"],ncrit,row["status"],row["thrust_N"],row["power_W"],flush=True)
    report = dict(schema="vortex.low-re/1",version=provider.__version__,geometry=request["geometry_hash"],
                  pose=request["pose_hash"],cells=cells,limits=limits,trials=trials,reference=reference,
                  scope="Model and transition sensitivity. Uncalibrated, Mach zero. Reference is a "
                        "separate closed symmetric 12% section. Only eligible rows support comparison.")
    (out/"low-re.json").write_text(json.dumps(report,allow_nan=False),encoding="utf8")
    for name,data in (("summary",[t["summary"] for t in trials]),("reference",reference)):
        (out/(name+".csv")).write_text(csv_text(data),encoding="utf8",newline="")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--re",type=float,nargs=2,default=[2500,90000])
    p.add_argument("--cells",type=int,default=24)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        import neuralfoil
        study(neuralfoil,args.folder,args.out,args.re,args.cells)
    except (ValueError,KeyError,OSError,ImportError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
