"""Refine KATANA Reynolds tables and test the lookup against fresh section queries."""
import argparse
from dataclasses import replace
import io
import json
from pathlib import Path

import numpy as np

from .case import Case
from .output import csv_text
from .polars import PolarGrid
from .sectionmodel import attach, build, predict
from .sectionstudy import coordinates, plan
from .solver import Run
from .study import stats


def refine(request, subdivisions):
    """Preserve each original level exactly, including the range boundaries."""
    if type(subdivisions) is not int or not 2 <= subdivisions <= 6:
        raise ValueError("Use 2 through 6 subdivisions per log Reynolds interval")
    levels = request["requested_Re"]
    if not 2<=len(levels) or not 0<levels[0] or any(b<=a for a,b in zip(levels,levels[1:])):
        raise ValueError("Use increasing positive Reynolds levels")
    fine = [levels[0]]
    for a,b in zip(levels,levels[1:]):
        fine.extend(np.geomspace(a,b,subdivisions+1)[1:-1].tolist())
        fine.append(b)
    if len(fine)>32:
        raise ValueError("Refinement exceeds 32 Reynolds levels")
    return dict(request,requested_Re=fine)


def coarse_table(report,levels):
    """The original knots come from the same evaluations as the refined model."""
    grid = report["grid"]
    rows = [row for row in grid["rows"] if row[1] in levels]
    return PolarGrid(dict(source=grid["source"],rows=rows)).data


def audit(provider,katana,report,base,case,rings):
    """Separate Reynolds interpolation error from incidence and span interpolation.

    Evaluate each bracketing profile directly at the strip Reynolds number
    and the two adjacent incidence knots. Apply the same linear weights as
    the tables. Both tables see exactly the same converged flow or final iterate.
    """
    grid = PolarGrid(report["grid"])
    span,_,_,angles = grid.axes
    profiles = report["request"]["sections"]
    r,re,alpha = (np.asarray(rings[key],float) for key in ("r_over_R","Re","alpha_deg"))
    if (len(case.stages())!=1 or len(span)!=len(profiles) or case.polar_grid is None
            or case.polar_grid["sha256"]!=grid.data["sha256"]):
        raise ValueError("Use a matching single-rotor refined solution")
    coarse = PolarGrid(base).evaluate(r,re,0.,alpha)
    fine = grid.evaluate(r,re,0.,alpha)
    if not np.array_equal(coarse[2],fine[2]):
        raise ValueError("Tables must have identical coverage")
    direct = np.zeros((3,len(r)))
    i = np.searchsorted(span,r).clip(1,len(span)-1)
    j = np.searchsorted(angles,alpha).clip(1,len(angles)-1)
    wr = ((r-span[i-1])/(span[i]-span[i-1])).clip(0,1)
    wa = ((alpha-angles[j-1])/(angles[j]-angles[j-1])).clip(0,1)
    for k,s in enumerate(profiles):
        weight = np.where(i==k,wr,np.where(i-1==k,1-wr,0.))
        use = (weight>0)&~fine[2]
        if not np.any(use):
            continue
        xy = np.loadtxt(io.StringIO(coordinates(katana,s)),skiprows=1)
        qre = np.tile(re[use],2)
        qa = np.r_[angles[j[use]-1],angles[j[use]]]
        primary,check = report["models"]
        cl,cd,q = predict(provider,xy,qre,qa,primary,report["ncrit"])
        _,_,q2 = predict(provider,xy,qre,qa,check,report["ncrit"])
        left,right = np.split(np.array([cl,cd,np.minimum(q,q2)]),2,axis=1)
        direct[:,use] += weight[use]*(left*(1-wa[use])+right*wa[use])
    strips = []
    for h,x in enumerate(r):
        ok = not fine[2][h]
        row = dict(r_R=float(x),Re=float(re[h]),alpha_deg=float(alpha[h]),covered=ok,
                   dT_N=rings["dT_N"][h],dQ_Nm=rings["dQ_Nm"][h])
        for p,(key,column) in enumerate((("Cl",0),("Cd",1),("confidence",3))):
            row[key+"_direct"] = float(direct[p,h]) if ok else None
            for label,model in (("coarse",coarse),("fine",fine)):
                row[key+"_"+label] = float(model[column][h])
        strips.append(row)
    return strips


def metrics(rows):
    valid = [s for s in rows if s["covered"]]
    out = dict(queries=len(rows),covered=len(valid))
    for model in ("coarse","fine"):
        for key in ("Cl","Cd","confidence"):
            errors = [abs(r[key+"_"+model]-r[key+"_direct"]) for r in valid]
            out[key+"_mae_"+model] = sum(errors)/len(errors) if errors else None
        out["missed_low_"+model] = sum(r["confidence_"+model]>=.8>r["confidence_direct"] for r in valid)
    for key,mask in (("below_10k",lambda x:x["Re"]<10000),
                     ("below_100k",lambda x:x["Re"]<100000),
                     ("review",lambda x:not x["covered"] or min(x["confidence_fine"],x["confidence_direct"])<.8)):
        flagged = [s for s in rows if mask(s)]
        out[key+"_strips"] = len(flagged)
        for load in ("dT_N","dQ_Nm"):
            total = sum(abs(r[load]) for r in rows)
            out[key+"_"+load+"_share"] = sum(abs(r[load]) for r in flagged)/total if total else None
    return out


def study(provider,katana,runs,out,subdivisions=4,limits=None):
    if out.exists():
        raise ValueError("Choose an unused output directory")
    _,req = plan(katana,runs)
    fine = refine(req,subdivisions)
    model,_ = build(provider,katana,fine,limits=limits)
    base = coarse_table(model,req["requested_Re"])
    out.mkdir(parents=True)
    (out/"model.json").write_text(json.dumps(model,allow_nan=False)+"\n",encoding="utf8")
    results,points = [],[]
    for i,run in enumerate(runs):
        c = replace(attach(Case.read(run/"case.json"),model),wake_enabled=False)
        sol = Run(c).solve()
        rows = audit(provider,katana,model,base,c,sol["rings"])
        data = metrics(rows)
        check = stats(sol,c,{})
        status,reason = check["status"],check["reason"]
        if data["missed_low_fine"]:
            reason = " | ".join(filter(None,(reason,"Direct section confidence below 0.8")))
            if status=="eligible":
                status = "review"
        origin = json.loads((run/"summary.json").read_bytes())["summary"]
        result = dict(index=i,cells_per_radius=c.cells_per_radius,rpm=c.rpm,collective_deg=c.collective_deg,
                      axial_m_s=c.axial_m_s,status=status,reason=reason,steps=check["steps"],
                      original_thrust_N=origin["thrust_N"],original_power_W=origin["shaft_power_W"],
                      thrust_N=check["thrust_N"],power_W=check["power_W"],**data)
        results.append(result)
        points.extend(dict(index=i,**row) for row in rows)
        (out/f"case-{i}.json").write_text(json.dumps(c.data(),allow_nan=False)+"\n",encoding="utf8")
        print("Run",i,status,reason,flush=True)
    summary = dict(schema="vortex.reynolds/1",original_levels=req["requested_Re"],
                   refined_levels=fine["requested_Re"],model=model["grid"]["sha256"],runs=results,
                   scope="Numerical Reynolds interpolation check at fixed final strip conditions. "
                         "Computed profiles at Mach zero. No measured coefficients. "
                         "Review and unsettled rows are diagnostics only.")
    (out/"study.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n",encoding="utf8")
    for name,rows in (("summary",results),("queries",points)):
        (out/(name+".csv")).write_text(csv_text(rows),encoding="utf8",newline="")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("katana",type=Path)
    p.add_argument("runs",nargs="+",type=Path)
    p.add_argument("--subdivisions",type=int,default=4)
    p.add_argument("--alpha",type=int,nargs=2)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        import neuralfoil as nf
        study(nf,args.katana,args.runs,args.out,args.subdivisions,args.alpha)
    except (ArithmeticError,ValueError,KeyError,OSError,ImportError,RuntimeError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
