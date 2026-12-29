"""Schedule rotor speed and collective over ordered steady operating points."""
import argparse
from dataclasses import replace
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")

from .case import MAX_CELLS, Case, number
from .output import csv_text
from .study import stats
from .trim import trim


LIMITS = ("max_power_W","max_abs_torque_Nm","max_tip_mach","max_rpm_step","max_pitch_step_deg")
ALLOWANCES = ("thrust_pct","thrust_N","power_pct","power_W")
KEYS = {"conditions","rpms","collective_deg","tolerance_N","verify_cells_per_radius",*LIMITS,*ALLOWANCES}


def validate(case,plan):
    if len(case.stages())!=1 or not isinstance(plan,dict) or set(plan)-KEYS:
        raise ValueError("Choose an isolated rotor and a schedule plan")
    points,rpms,pitch = (plan.get(k) for k in ("conditions","rpms","collective_deg"))
    if not isinstance(points,list) or not 1<=len(points)<=24:
        raise ValueError("Supply one to 24 ordered operating conditions")
    if not isinstance(rpms,list) or not 1<=len(rpms)<=16 or len(rpms)*len(points)>96:
        raise ValueError("Choose up to 16 speeds and at most 96 trims")
    if any(not 1<=number(v,"RPM")<=100000 for v in rpms) or len(set(rpms))!=len(rpms):
        raise ValueError("Use distinct speeds from 1 to 100000 rpm")
    if (not isinstance(pitch,list) or len(pitch)!=2 or
            not -60<=number(pitch[0],"Low pitch")<number(pitch[1],"High pitch")<=60):
        raise ValueError("Supply increasing collective limits in degrees")
    for key in (*LIMITS,*ALLOWANCES):
        x = number(plan.get(key,0),key)
        if x<0 or (key.endswith("_pct") and x>=100):
            raise ValueError("Use nonnegative limits and percentages below 100")
    grid = plan.get("verify_cells_per_radius")
    if grid is not None and (type(grid)!=int or not case.cells_per_radius<grid<=MAX_CELLS):
        raise ValueError("Choose a finer verification grid through 60 cells/R")
    tolerance = number(plan.get("tolerance_N"),"Thrust tolerance")
    for p in points:
        if not isinstance(p,dict) or set(p)!={"axial_m_s","density_kg_m3","thrust_N","duration_s"}:
            raise ValueError("Each point needs axial speed, density, required thrust and duration")
        if not 0<tolerance<number(p["thrust_N"],"Thrust") or number(p["duration_s"],"Seconds")<=0:
            raise ValueError("Use positive duration and tolerance below required thrust")
        if not (0<=number(p["axial_m_s"],"Airspeed")<=150 and .01<=number(p["density_kg_m3"],"Density")<=5):
            raise ValueError("Check axial speed and density")


def _allowed(a,b,plan):
    return (abs(a["rpm"]-b["rpm"])<=plan.get("max_rpm_step",math.inf)
            and abs(a["collective_deg"]-b["collective_deg"])<=plan.get("max_pitch_step_deg",math.inf))


def select(rows,plan):
    """Shortest path through condition layers. Break ties deterministically by trial ID."""
    previous = []
    for i in range(1,len(plan["conditions"])+1):
        current = []
        for r in rows:
            if r["condition"]!=i or r["status"]!="eligible":
                continue
            options = [(cost,path) for cost,path,prior in previous if _allowed(prior,r,plan)]
            if i==1:
                options = [(0.,())]
            if options:
                cost,path = min(options)
                current.append((cost+r["upper_Wh"],path+(r["trial"],),r))
        if not current:
            return [],f"No eligible path through condition {i}"
        previous = current
    return list(min(previous,key=lambda v:v[:2])[1]),""


def margins(row,required,plan):
    factor = 1-plan.get("thrust_pct",0.)/100
    lower = row["thrust_N"]*factor-plan.get("thrust_N",0.)
    upper = row["power_W"]*(1+plan.get("power_pct",0.)/100)+plan.get("power_W",0.)
    failures = []
    if lower<required or lower>required+factor*plan["tolerance_N"]+1e-12:
        failures.append("thrust target")
    if upper>plan.get("max_power_W",math.inf):
        failures.append("power allowance")
    if row["tip_mach"]>plan.get("max_tip_mach",math.inf):
        failures.append("tip Mach")
    return lower,upper,failures


def _point(case,plan,index,rpm,trial,emit,inspect,verify,elastic=None):
    p = plan["conditions"][index-1]
    tol = plan["tolerance_N"]
    factor = 1-plan.get("thrust_pct",0.)/100
    target = (p["thrust_N"]+plan.get("thrust_N",0.))/factor+tol/2
    grid = plan["verify_cells_per_radius"] if verify else case.cells_per_radius
    row = dict(trial=trial,condition=index,verification=verify,cells_per_radius=grid,
               axial_m_s=p["axial_m_s"],density_kg_m3=p["density_kg_m3"],duration_s=p["duration_s"],
               required_N=p["thrust_N"],rpm=rpm,collective_deg=None,status="failed",reason="",warnings="",
               thrust_N=None,thrust_lower_N=None,power_W=None,power_upper_W=None,torque_Nm=None,
               tip_mach=None,upper_Wh=None,energy_Wh=None,iterations=None)
    def monitor(iteration,value,step):
        if emit:
            emit(condition=index,rpm=rpm,iteration=iteration,step=step,verification=verify)
    try:
        design = replace(case,rpm=rpm,axial_m_s=p["axial_m_s"],density_kg_m3=p["density_kg_m3"],
                         cells_per_radius=grid,wake_enabled=False)
        low,high = plan["collective_deg"]
        result = trim(design,dict(control="collective_deg",metric="thrust_N",target=target,
                                  low=low,high=high,tolerance=tol/2),monitor,
                      **({"elastic":elastic} if elastic is not None else {}))
        actual = Case.parse(result["case"])
        measures = stats(result,actual,plan)
        row.update({k:measures[k] for k in ("status","reason","warnings","thrust_N","power_W","torque_Nm","tip_mach")})
        lower,upper,failures = margins(row,p["thrust_N"],plan)
        if elastic is not None:
            info = result["elastic"]
            row.update({k:v for k,v in info.items() if k!="spec"})
            if info["peak_twist_deg"]>elastic["max_twist_deg"]:
                failures.append("elastic twist")
        hours = p["duration_s"]/3600
        row.update(collective_deg=actual.collective_deg,iterations=len(result["trim"]["trials"]),
                   thrust_lower_N=lower,power_upper_W=upper,upper_Wh=upper*hours,energy_Wh=row["power_W"]*hours)
        if row["status"]=="eligible":
            if inspect:
                values,violations = inspect(actual,result)
                row.update(values)
                failures.extend(violations)
            if failures:
                row.update(status="outside limits",reason=" | ".join(failures))
    except (ValueError,ArithmeticError) as exc:
        row.update(status="failed",reason=str(exc))
    return row


def schedule(case,plan,emit=None,inspect=None,elastic=None):
    validate(case,plan)
    if elastic is not None:
        from .elastic import validate as check
        check(elastic)
    rows = []
    for index in range(1,len(plan["conditions"])+1):
        for rpm in sorted(plan["rpms"]):
            rows.append(_point(case,plan,index,rpm,len(rows)+1,emit,inspect,False,elastic))
    path,reason = select(rows,plan)
    selected = [rows[i-1] for i in path]
    checks = []
    if selected and plan.get("verify_cells_per_radius"):
        for r in selected:
            checks.append(_point(case,plan,r["condition"],r["rpm"],r["trial"],emit,inspect,True,elastic))
        valid,reason = select(checks,plan)
        selected = checks if valid else []
        if not valid:
            reason = "Finer grid. "+reason
    return dict(schema="vortex.schedule/1",case=case.data(),plan=plan,rows=rows,verification=checks,elastic=elastic,
                search_trials=path,selected=selected,reason=reason,status="selected" if selected else "withheld",
                energy_Wh=sum(r["energy_Wh"] for r in selected) if selected else None,
                upper_Wh=sum(r["upper_Wh"] for r in selected) if selected else None,
                scope="Steady shaft energy only. No transition or electrical losses. Verification re-trims pitch at selected speeds.")


def table(rows):
    columns = dict.fromkeys(k for r in rows for k in r)
    return csv_text([{**columns,**r} for r in rows])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",type=Path)
    p.add_argument("plan",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Use a new output directory")
        def emit(**state):
            if state["iteration"]==1 and state["step"]==0:
                print("Check" if state["verification"] else "Search",state["condition"],state["rpm"],"rpm",flush=True)
        r = schedule(Case.read(args.case),json.loads(args.plan.read_text(encoding="utf-8-sig")),emit)
        args.out.mkdir(parents=True)
        (args.out/"schedule.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        (args.out/"trials.csv").write_text(table(r["rows"]+r["verification"]),encoding="utf-8",newline="")
        if r["selected"]:
            (args.out/"controls.csv").write_text(table(r["selected"]),encoding="utf-8",newline="")
        print(r["status"],r["reason"],r["upper_Wh"],"Wh upper")
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
