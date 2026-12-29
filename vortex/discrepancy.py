"""Isolate tip reversal and collective-reference sensitivity without tuning the solver."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from .case import Case
from .disk import Disk
from .forward import compare
from .output import csv_text
from .solver import Run
from .study import stats


def trace(case, result):
    disk = Disk(case)
    still = disk.loads(np.zeros_like(disk.r), 0.)
    r = result["rings"]
    rows = []
    for i, radius in enumerate(r["r_over_R"]):
        rows.append(dict(r_over_R=radius, pitch_deg=r["pitch_deg"][i],
                         still_Cl=float(still["Cl"][i]), still_limited=bool(still["polar_limited"][i]),
                         still_confidence=float(still["polar_confidence"][i]),
                         **{k:r[k][i] for k in ("dr_m","alpha_deg","Cl","Cd","Re","axial_m_s",
                                              "dT_N","polar_limited","polar_confidence")}))
    return rows


def refinement(case, levels):
    if len(case.stages())!=1 or case.polar_grid is None or case.axial_m_s:
        raise ValueError("Provide one hovering rotor with a station grid")
    if not 2<=len(levels)<=8 or sorted(set(levels))!=list(levels):
        raise ValueError("Choose two to eight increasing grids")
    results, strips = [], []
    for n in levels:
        for mode in ("station","generic"):
            c = replace(case,cells_per_radius=n,wake_enabled=False,
                        polar_grid=case.polar_grid if mode=="station" else None,
                        source_notes=case.source_notes if mode=="station" else ["Generic control run"])
            run = Run(c).solve()
            rows = trace(c,run)
            strips.extend(dict(cells=n,model=mode,**r) for r in rows)
            reversed_rows = [r for r in rows if r["axial_m_s"]<0]
            state = stats(run,c,{})
            results.append(dict(cells=n,model=mode,**{k:state[k] for k in
                ("status","reason","steps","thrust_N","power_W")},
                min_axial_m_s=min(r["axial_m_s"] for r in rows),
                reverse_start_R=min((r["r_over_R"] for r in reversed_rows),default=None),
                reversed_width_R=sum(r["dr_m"] for r in reversed_rows)/c.radius_m,
                reversed_strips=len(reversed_rows),
                reversed_negative_load=sum(r["dT_N"]<0 for r in reversed_rows),
                negative_still_Cl=sum(r["still_Cl"]<0 and not r["still_limited"] for r in rows),
                negative_load_N=sum(min(0.,r["dT_N"]) for r in rows)))
    return dict(schema="vortex.tip-check/1",case=case.data(),rows=results,strips=strips,
                scope="Paired mean fields. Still coefficients use zero induced speed. No physical reversal inferred.")


def datum(case,text,refs=(.75,.5,.24),samples=144):
    if len(case.sections)!=2 or len(case.stages())!=1 or case.sections[0][1]!=case.sections[-1][1]:
        raise ValueError("Use a rectangular, linearly twisted single rotor")
    (root,chord,a),(_,_,b) = case.sections
    if not 2<=len(set(refs))==len(refs)<=8 or not all(root<=x<=1 for x in refs):
        raise ValueError("Choose distinct reference radii within the blade")
    slope = (b-a)/(1-root)
    model = dict(inflow="linear",inertia_kg_m2=.04,first_moment_kg_m=.075,hinge_m=.0508,harmonics=4)
    runs = []
    for ref in refs:
        c = replace(case,sections=[(r,chord,(r-ref)*slope) for r in (root,1.)],
                    source_notes=[f"Diagnostic collective datum {ref:g} R. Assumed ROBIN mass moments."])
        trial = compare(c,text,"ROBIN | NASA TM-2000-210286 table 4",samples,model=model)
        if any(x["quantity"]!="CT_per_sigma" for x in trial["rows"]):
            raise ValueError("Use CT_per_sigma observations only")
        runs.append(trial)
    common = [i for i,_ in enumerate(runs[0]["rows"])
              if all(r["rows"][i]["status"]=="compared" for r in runs)]
    rows = []
    for ref,run in zip(refs,runs):
        errors = [run["rows"][i]["error"] for i in common]
        rows.append(dict(reference_R=ref,tip_twist_deg=(1-ref)*slope,
                         compared=sum(x["status"]=="compared" for x in run["rows"]),
                         common=len(common),common_bias=float(np.mean(errors)) if errors else None,
                         common_mae=float(np.mean(np.abs(errors))) if errors else None))
    return dict(schema="vortex.datum-check/1",rows=rows,runs=runs,common_indices=common,
                scope="ROBIN pitch hypotheses on a common subset. No datum selected from the measurements.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",type=Path)
    p.add_argument("--robin",type=Path,help="ROBIN observations for the datum check instead of tip refinement")
    p.add_argument("--levels",type=int,nargs="+",default=[12,16,20,24])
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    try:
        if a.out.exists():
            raise ValueError("Choose a new folder")
        c = Case.read(a.case)
        result = datum(c,a.robin.read_text(encoding="utf8")) if a.robin else refinement(c,a.levels)
        a.out.mkdir(parents=True)
        for key in ("rows","strips"):
            if key in result:
                (a.out/(key+".csv")).write_text(csv_text(result[key]),encoding="utf8",newline="")
        (a.out/"report.json").write_text(json.dumps(result,allow_nan=False,indent=2),encoding="utf8")
    except (OSError,ValueError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
