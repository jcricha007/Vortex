"""Sensitivity of equal-thrust power differences to grid, conditions and power error."""
from dataclasses import replace

from .case import MAX_CELLS, Case, number


def scenarios(case, plan):
    if "match_thrust" not in plan:
        raise ValueError("Power uncertainty requires equal-thrust matching")
    spec = plan["uncertainty"]
    if not isinstance(spec,dict) or set(spec)-{"power_W","power_pct","grids","conditions"}:
        raise ValueError("Expected absolute and relative power bounds, grids and optional conditions")
    if not {"power_W","power_pct"} & spec.keys():
        raise ValueError("Specify a power error bound per reading")
    absolute = number(spec.get("power_W",0.),"Power error in W")
    percent = number(spec.get("power_pct",0.),"Power error in percent")
    if absolute<0 or not 0<=percent<100:
        raise ValueError("Power bounds must be nonnegative and percent below 100")
    grid = plan.get("verify_cells_per_radius") or case.cells_per_radius
    levels = spec.get("grids",[])
    if not isinstance(levels,list) or any(type(n)!=int or not 8<=n<=MAX_CELLS for n in levels):
        raise ValueError("Choose comparison grids from 8 to 60 cells/R")
    levels = sorted({case.cells_per_radius, grid, *levels})
    conditions = spec.get("conditions",[])
    if not isinstance(conditions,list) or len(levels)*(len(conditions)+1)>12:
        raise ValueError("Use at most 12 grid and condition combinations")
    operating = [(case.axial_m_s,case.density_kg_m3)]
    for condition in conditions:
        if (not isinstance(condition,dict) or not condition
                or set(condition)-{"axial_m_s","density_kg_m3"}):
            raise ValueError("Each additional condition supplies axial speed or air density")
        c = replace(case, **condition)
        point = (c.axial_m_s,c.density_kg_m3)
        if point in operating:
            raise ValueError("Duplicate operating condition")
        operating.append(point)
    return [dict(cells_per_radius=n,axial_m_s=v,density_kg_m3=rho,
                 nominal=(n==grid and (v,rho)==operating[0])) for v,rho in operating for n in levels]


def _trim_allowance(row):
    # Use the largest observed secant magnitude. An exact endpoint needs no adjustment.
    if row["error_N"]==0:
        return 0.
    trials = sorted((x["thrust_N"],x["shaft_power_W"]) for x in row["trials"])
    slopes = []
    for (t0,p0),(t1,p1) in zip(trials,trials[1:]):
        if t0==t1:
            if p0!=p1:
                return None
        else:
            slopes.append(abs((p1-p0)/(t1-t0)))
    return max(slopes)*abs(row["error_N"]) if slopes else None


def interval(pair, spec):
    if pair["status"]!="matched":
        return dict(status="withheld",reason=pair["reason"])
    base, selected = (pair["points"][key] for key in ("baseline","selected"))
    powers = base["power_W"], selected["power_W"]
    allowances = [_trim_allowance(p) for p in (base,selected)]
    if None in allowances:
        return dict(status="withheld",reason="No observed power slope for nonzero trim error")
    error = 2*spec.get("power_W",0.) + spec.get("power_pct",0.)/100*sum(powers)
    total = error+sum(allowances)
    saving = powers[0]-powers[1]
    return dict(status="evaluated",reason="",baseline_W=powers[0],selected_W=powers[1],
                saving_W=saving,reading_allowance_W=error,trim_allowance_W=sum(allowances),
                lower_W=saving-total,upper_W=saving+total,
                baseline_collective_deg=base["collective_deg"],selected_collective_deg=selected["collective_deg"],
                mismatch_N=pair["mismatch_N"])


def assess(case, report, emit=None):
    from .optimize import _compare
    plan = report["plan"]
    matrix = scenarios(case,plan)
    rows, pairs = [], []
    spec = plan["uncertainty"]
    for i,point in enumerate(matrix,1):
        def progress(**event):
            if emit:
                emit(scenario=i,scenarios=len(matrix),grid=point["cells_per_radius"],**event)
        if point["nominal"] or not report["best"]:
            pair = report["matched_thrust"]
        else:
            try:
                def operating(c):
                    return replace(c,axial_m_s=point["axial_m_s"],density_kg_m3=point["density_kg_m3"])
                selected = operating(Case.parse(report["best_case"]))
                trial = dict(best=report["best"],best_case=selected.data(),
                             plan=dict(plan,verify_cells_per_radius=point["cells_per_radius"]))
                pair = _compare(operating(case),trial,progress,None)
            except (ValueError,ArithmeticError) as exc:
                pair = dict(status="withheld",reason=str(exc))
        rows.append(dict(scenario=i,**point,**interval(pair,spec)))
        pairs.append(pair)
    columns = dict.fromkeys(key for row in rows for key in row)
    rows = [{**columns,**row} for row in rows]
    result = dict(schema="vortex.uncertainty/1",status="withheld",rows=rows,pairs=pairs,
                  lower_W=None,upper_W=None,scope="Sampled sensitivity with bounded power errors. No model bias bound.")
    if all(row["status"]=="evaluated" for row in rows):
        low = min(row["lower_W"] for row in rows)
        high = max(row["upper_W"] for row in rows)
        status = "lower power" if low>0 else "higher power" if high<0 else "unresolved"
        result.update(status=status,lower_W=low,upper_W=high,
                      worst_scenario=min(rows,key=lambda r:r["lower_W"])["scenario"])
    return result
