"""Check fixed controls and geometry across an operating envelope during search."""
from dataclasses import replace
import math

from .case import number


def prepare(case,plan):
    if not isinstance(plan,dict) or "envelope" not in plan:
        return plan
    spec = plan["envelope"]
    keys = {"conditions","power_W","power_pct","thrust_N","thrust_pct"}
    if not isinstance(spec,dict) or set(spec)-keys:
        raise ValueError("Expected operating conditions and power or thrust allowances")
    for k in keys-{"conditions"}:
        value = number(spec.get(k,0.),k)
        if value<0 or (k.endswith("_pct") and value>=100):
            raise ValueError("Use nonnegative allowances and percentages below 100")
    conditions = spec.get("conditions")
    if not isinstance(conditions,list) or not 1<=len(conditions)<=11:
        raise ValueError("Specify 1 to 11 additional operating conditions")
    seen = {(case.axial_m_s,case.density_kg_m3)}
    for change in conditions:
        if (not isinstance(change,dict) or not change
                or set(change)-{"axial_m_s","density_kg_m3"}):
            raise ValueError("Use axial speed and/or density per condition")
        state = replace(case,**change)
        key = (state.axial_m_s,state.density_kg_m3)
        if key in seen:
            raise ValueError("Duplicate operating condition")
        seen.add(key)
    if "match_thrust" in plan:
        sensitivity = plan.get("uncertainty",{})
        if not isinstance(sensitivity,dict) or sensitivity.get("conditions",conditions)!=conditions:
            raise ValueError("Use the same operating conditions for the matched-thrust comparison")
        defaults = dict(conditions=conditions,power_W=spec.get("power_W",0.),power_pct=spec.get("power_pct",0.))
        return dict(plan,uncertainty={**defaults,**sensitivity})
    return plan


def bounds(measures,spec,plan,score):
    row = dict(measures)
    low = row["thrust_N"]-abs(row["thrust_N"])*spec.get("thrust_pct",0.)/100-spec.get("thrust_N",0.)
    high = row["power_W"]+abs(row["power_W"])*spec.get("power_pct",0.)/100+spec.get("power_W",0.)
    if row["status"] in ("eligible","outside limits"):
        reasons = [row["reason"]] if row["reason"] else []
        if low<plan["min_thrust_N"] and "min_thrust_N" not in row["reason"]:
            reasons.append("thrust lower bound")
        cap = plan.get("max_power_W")
        if cap is not None and cap<high and "max_power_W" not in row["reason"]:
            reasons.append("power upper bound")
        if reasons:
            row.update(status="outside limits",reason=" | ".join(reasons))
    bounded = dict(row,thrust_N=low,power_W=high)
    rank = score(bounded,plan)
    row.update(thrust_lower_N=low,power_upper_W=high,status=bounded["status"],
               reason=bounded["reason"],violation=bounded.get("violation"))
    return row,rank


def evaluate(design,nominal,plan,summary,report,solve,score,emit,verification):
    spec = plan["envelope"]
    changes = [{},*spec["conditions"]]
    details, ranks = [], []
    for index,change in enumerate(changes,1):
        def progress(step,_):
            if emit:
                emit(trial=summary["trial"],budget=plan.get("budget",24),condition=index,
                     conditions=len(changes),step=step,best=report["best"],
                     verification=state.cells_per_radius if verification else None)
        try:
            state = replace(design,**change)
            if index==1:
                measures = nominal
            else:
                progress(0,None)
                measures = solve(state,progress)
            point,rank = bounds(measures,spec,plan,score)
        except (ValueError,ArithmeticError) as exc:
            point = dict(status="failed",reason=str(exc))
            rank = (2,math.inf,math.inf)
        fields = ("status","reason","warnings","thrust_N","thrust_lower_N","power_W",
                  "power_upper_W","torque_Nm","tip_mach","violation","steps")
        details.append(dict(trial=summary["trial"],verification=verification,condition=index,
                            axial_m_s=change.get("axial_m_s",design.axial_m_s),
                            density_kg_m3=change.get("density_kg_m3",design.density_kg_m3),
                            cells_per_radius=design.cells_per_radius,**{k:point.get(k) for k in fields}))
        ranks.append(rank)
    report["operating_points"].extend(details)
    worst = max(range(len(details)),key=lambda j:ranks[j])
    limiting = details[worst]
    summary.update(status=limiting["status"],violation=limiting["violation"])
    if ranks[worst][0]:
        summary["reason"] = f"Condition {worst+1} — {limiting['reason'] or limiting['status']}"
    if any(r[0]==2 for r in ranks):
        return (2,math.inf,math.inf)
    peak = max(details,key=lambda p:p["power_upper_W"])
    minimum = min(details,key=lambda p:p["thrust_lower_N"])
    summary.update(power_upper_W=peak["power_upper_W"],thrust_lower_N=minimum["thrust_lower_N"],
                   power_condition=peak["condition"],thrust_condition=minimum["condition"])
    return (*ranks[worst][:2],peak["power_upper_W"])
