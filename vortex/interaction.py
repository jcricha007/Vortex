"""Compare co- and counter-rotating stages with their matched isolated rotors."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

from .case import Case, number
from .output import csv_text
from .solver import Run
from .study import stats

REFERENCE = Path(__file__).resolve().parents[1]/"examples"/"nagashima.json"
MEASURED = (.0059,.0038)
FIELDS = ("axial_m_s","swirl_m_s","alpha_deg","dT_N","dQ_Nm")


def reference(case):
    """Match only the published condition, never nearby gaps or altered controls."""
    nominal = Case.read(REFERENCE)
    def key(c):
        return (c.radius_m,c.blade_count,c.root,c.rotation,c.rpm,c.collective_deg,
                c.axial_m_s,c.sections,c.density_kg_m3,c.speed_of_sound_m_s,c.viscosity_m2_s)
    if (len(case.stages())!=2 or
            abs(case.secondary["spacing_R"]-nominal.secondary["spacing_R"])>1.e-10 or
            any(key(a)!=key(b) for (a,_),(b,_) in zip(case.stages(),nominal.stages()))):
        return None
    return MEASURED


def _trial(c, emit, i, total,seed_cells=None, *, shift_cells=0.,min_travel_R=10.):
    initialization = None
    phase = "coarse" if seed_cells else "target"
    def progress(step, _):
        if emit:
            emit(point=i,total=total,step=step,phase=phase)
    progress(0,None)
    try:
        run = Run(c,shift_cells=shift_cells)
        if seed_cells:
            coarse = Run(replace(c,cells_per_radius=seed_cells))
            coarse.solve(progress)
            if coarse.converged:
                run.initialize_from(coarse)
            initialization = dict(cells_per_radius=seed_cells,steps=coarse.steps,used=coarse.converged)
            phase = "target"
            progress(0,None)
        result = run.solve(progress,min_travel_R=min_travel_R)
        check = stats(result,c,{})
    except (ArithmeticError,ValueError) as exc:
        return dict(status="failed",reason=f"{phase} grid {exc}",stages=[],warnings="",
                    initialization=initialization,history=[])
    return dict(status=check["status"],reason=check["reason"],stages=result["stages"],
                warnings=check["warnings"],steps=check["steps"],initialization=initialization,
                history=result["history"])


def check_start(seeded,uniform,tolerance_pct):
    """Compare each stage against the same controls started from uniform flow."""
    comparison = dict(uniform_status=uniform["status"],uniform_history=uniform["history"],
                      tolerance_pct=tolerance_pct,stages=[],maximum_pct=None,passed=False)
    issue = ""
    if not (seeded.get("initialization") or {}).get("used"):
        issue = "Coarse initialization unavailable"
    elif uniform["status"]!="eligible":
        issue = "Uniform start "+uniform["status"]+" "+uniform["reason"]
    elif seeded["status"]=="eligible":
        for a,b in zip(seeded["stages"],uniform["stages"],strict=True):
            row = {}
            for k in ("thrust_N","torque_Nm"):
                x,y = a["summary"][k],b["summary"][k]
                row[k+"_pct"] = 100*(x-y)/abs(y)
                row["uniform_"+k] = y
            comparison["stages"].append(row)
        maximum = max(abs(v) for r in comparison["stages"] for k,v in r.items() if k.endswith("_pct"))
        comparison.update(maximum_pct=maximum,passed=maximum<=tolerance_pct)
        if not comparison["passed"]:
            issue = f"Start sensitivity {maximum:.4g}% exceeds {tolerance_pct:g}%"
    if issue:
        if seeded["status"]=="eligible":
            seeded["status"] = "review"
        seeded["reason"] = " | ".join(filter(None,(seeded["reason"],issue)))
    return comparison


def _compare(case, pair, alone):
    hand = case.rotation*case.secondary_case().rotation
    gap = case.secondary["spacing_R"]
    ref = reference(case)
    trials = [pair,*alone]
    reason = " | ".join(f"{name} {r['reason']}" for name,r in
                        zip(("Pair","Isolated R1","Isolated R2"),trials) if r["reason"])
    warnings = list(dict.fromkeys(s for r in trials for s in r["warnings"].split(" | ") if s))
    state = next((s for s in ("failed","unsettled","review") if any(r["status"]==s for r in trials)),
                 "eligible")
    ok = state=="eligible"
    record = dict(spacing_R=gap, relative_rotation=hand, status=state, reason=reason,
                  pair_status=pair["status"], upper_status=alone[0]["status"],lower_status=alone[1]["status"],
                  thrust_N=None, isolated_thrust_N=None, thrust_ratio=None,
                  power_W=None, isolated_power_W=None, power_ratio=None, net_torque_Nm=None,
                  upper_share=None, upper_CT=None, lower_CT=None, upper_measured_CT=None,
                  lower_measured_CT=None, upper_error_pct=None,lower_error_pct=None,
                  warnings=" | ".join(warnings))
    stages, profiles = [], []
    for name,trial in zip(("pair","upper","lower"),trials,strict=True):
        last = trial["history"][-1] if trial["history"] else {}
        record[name+"_start_delta_pct"] = (trial.get("start_check") or {}).get("maximum_pct")
        for k in ("step","travel_R","load_change","field_change","field_component","field_r_R","field_z_R"):
            record[name+"_"+k] = last.get(k)
    if state in ("failed","unsettled"):
        return record, stages, profiles
    t,p,q,t0,p0 = 0.,0.,0.,0.,0.
    for j,(side,(c,_)) in enumerate(zip(("upper","lower"),case.stages(),strict=True)):
        a,b = pair["stages"][j],alone[j]["stages"][0]
        u,v = a["summary"],b["summary"]
        t += u["thrust_N"]
        p += u["shaft_power_W"]
        q += u["torque_Nm"]
        t0 += v["thrust_N"]
        p0 += v["shaft_power_W"]
        obs = ref[j] if ref else None
        record[side+"_CT"] = u["CT"]
        record[side+"_measured_CT"] = obs
        record[side+"_error_pct"] = 100*(u["CT"]/obs-1) if obs and ok else None
        identity = dict(spacing_R=gap, relative_rotation=hand,stage=j+1,status=state)
        row = dict(**identity,rpm=c.rpm,rotation=c.rotation,collective_deg=c.collective_deg,
                   pair_steps=pair["steps"],isolated_steps=alone[j]["steps"])
        for k in ("thrust_N","torque_Nm","shaft_power_W","CT","CQ","CP"):
            row[k] = u[k]
            row["isolated_"+k] = v[k]
            row["delta_"+k] = u[k]-v[k] if ok else None
        stages.append(row)
        for i,(r,s) in enumerate(zip(a["rings"]["r_over_R"],b["rings"]["r_over_R"],strict=True)):
            if r!=s:
                raise ValueError("Pair and isolated annuli differ")
            strip = dict(**identity,r_R=float(r))
            for k in FIELDS:
                x,y = float(a["rings"][k][i]),float(b["rings"][k][i])
                strip[k],strip["isolated_"+k] = x,y
                strip["delta_"+k] = x-y if ok else None
            profiles.append(strip)
    record.update(thrust_N=t, isolated_thrust_N=t0, power_W=p, isolated_power_W=p0, net_torque_Nm=q)
    if ok:
        record.update(thrust_ratio=t/t0,power_ratio=p/p0,upper_share=stages[0]["thrust_N"]/t)
    return record, stages, profiles


def isolated_lower(pair):
    # Grid.nu uses primary tip speed. Hold absolute diffusion fixed even
    # when the lower shaft runs at a different speed from the upper one.
    lower = pair.secondary_case()
    if lower.rpm == pair.rpm:
        return lower
    ratio = pair.eddy_viscosity_ratio*pair.tip_speed/lower.tip_speed
    if ratio > .01:
        raise ValueError("Matching isolated diffusion would exceed the eddy viscosity ratio limit")
    return replace(lower,eddy_viscosity_ratio=ratio)


def study(case, gaps=None, hands=None, emit=None, *, seed_cells=None,start_tolerance_pct=None,min_travel_R=10.):
    if len(case.stages())!=2:
        raise ValueError("Enable both rotors before comparing their interaction")
    if not 10<=number(min_travel_R,"Minimum flow travel")<=1000:
        raise ValueError("Require minimum travel from 10 to 1000 radii")
    if seed_cells is not None and (type(seed_cells) is not int or not 8<=seed_cells<case.cells_per_radius):
        raise ValueError("Start at 8 or more cells/R below the target resolution")
    verify = start_tolerance_pct is not None
    if verify and (not seed_cells or not 0<number(start_tolerance_pct,"Start tolerance")<=100):
        raise ValueError("Start verification needs a coarser grid and a positive tolerance up to 100%")
    if gaps is None:
        gaps = [case.secondary["spacing_R"]]
    if hands is None:
        hands = [case.secondary_case().rotation*case.rotation]
    if (not isinstance(gaps,(tuple,list)) or not 1<=len(gaps)<=12
            or not isinstance(hands,(tuple,list)) or not 1<=len(hands)<=2
            or any(type(h) is not int or h not in (-1,1) for h in hands)):
        raise ValueError("Use 1–12 spacings and relative rotation −1 or +1")
    gaps = [number(g,"spacing") for g in gaps]
    if len(set(gaps))!=len(gaps) or len(set(hands))!=len(hands):
        raise ValueError("Use distinct gaps and relative rotations")
    # Validate the entire matrix before starting. Each lower variant keeps its
    # resolved pitch, speed, profile, cutout and geometry when isolated.
    base = replace(case,wake_enabled=False)
    pairs = [replace(base,secondary=dict(base.secondary,rotation=h*case.rotation,spacing_R=g))
             for h in hands for g in gaps]
    variants = {h*base.rotation:isolated_lower(pairs[i*len(gaps)]) for i,h in enumerate(hands)}
    count = 1 + len(hands) + len(pairs)
    total = count*(2 if verify else 1)
    trials = []
    def solve(c,role):
        index = len(trials)*(2 if verify else 1)+1
        trial = _trial(c,emit,index,total,seed_cells,min_travel_R=min_travel_R)
        if verify:
            uniform = _trial(c,emit,index+1,total,min_travel_R=min_travel_R)
            trial["start_check"] = check_start(trial,uniform,start_tolerance_pct)
        trials.append(dict(role=role,rotation=c.rotation,spacing_R=c.secondary["spacing_R"] if c.secondary else None,
                           lower_rotation=c.secondary_case().rotation if c.secondary else None,
                           start_check=trial.get("start_check"),
                           **{k:trial[k] for k in ("status","reason","initialization","history")}))
        return trial
    upper = solve(replace(base,secondary=None),"upper")
    lowers = {}
    rows, stages, profiles = [],[],[]
    for c in pairs:
        lower = variants[c.secondary["rotation"]]
        if lower.rotation not in lowers:
            lowers[lower.rotation] = solve(lower,"lower")
        pair = solve(c,"pair")
        row,details,rings = _compare(c,pair,[upper,lowers[lower.rotation]])
        rows.append(row)
        stages.extend(details)
        profiles.extend(rings)
    return dict(schema="vortex.interaction/1", case=base.data(), solves=total,
                trials=trials,seed_cells=seed_cells,coarse_solves=count if seed_cells else 0,
                start_tolerance_pct=start_tolerance_pct,min_travel_R=min_travel_R,
                rows=rows,stages=stages,profiles=profiles,
                effective_viscosity_m2_s=base.viscosity_m2_s+base.eddy_viscosity_ratio*base.tip_speed*base.radius_m,
                source="Nagashima via NASA TP 3675 Fig. 27 and Lee et al. (2009) Fig. 7"
                       if any(reference(c) for c in pairs) else None,
                scope="Steady mean interaction at fixed controls. Both isolates use the common disk origin. "
                      "Ratios use summed isolated loads. Swirl and torque are signed about +Z. "
                      "No phase resolution or equal-thrust adjustment.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",type=Path)
    p.add_argument("--spacing",nargs="+",type=float)
    p.add_argument("--hands",nargs="+",type=int)
    p.add_argument("--cells",type=int)
    p.add_argument("--seed-cells",type=int,help="initialize each target from its own coarser solution")
    p.add_argument("--start-tolerance-pct",type=float,help="also check uniform starts against this percent limit")
    p.add_argument("--max-steps",type=int,help="limit per grid, up to 20000")
    p.add_argument("--min-travel",type=float,default=10.,help="minimum target-grid flow travel in radii")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose a new folder")
        case = Case.read(args.case)
        if args.cells is not None:
            case = replace(case,cells_per_radius=args.cells)
        if args.max_steps is not None:
            case = replace(case,max_steps=args.max_steps)
        report = study(case,args.spacing,args.hands,seed_cells=args.seed_cells,
                       start_tolerance_pct=args.start_tolerance_pct,min_travel_R=args.min_travel)
        args.out.mkdir(parents=True)
        for key in ("rows","stages","profiles"):
            if report[key]:
                (args.out/(key+".csv")).write_text(csv_text(report[key]),encoding="utf8",newline="")
        (args.out/"interaction.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
        print(report["solves"],"target solves,",report["coarse_solves"],"coarse solves,",
              sum(r["status"]=="eligible" for r in report["rows"]),
              "of",len(report["rows"]),"pair settings eligible")
        return 2 if any(r["status"] in ("failed","unsettled") for r in report["rows"]) else 0
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    raise SystemExit(main())
