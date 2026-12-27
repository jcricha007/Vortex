"""Repeatable one- and two-axis operating studies, independent of OpenFOAM."""
import argparse
import itertools
import json
import math
import os
import sys
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from . import __version__
from .case import Case, number
from .output import csv_text, records
from .solver import Run
from .spectrum import analyze
from .sensitivity import changes, sensitivity_axes
from .wake import simulate

PRIMARY = {"rpm", "collective_deg", "axial_m_s", "blade_count", "cells_per_radius", "domain_scale"}
SECONDARY = {"secondary_rpm":"rpm", "secondary_collective_deg":"collective_deg",
             "secondary_blades":"blade_count", "spacing_R":"spacing_R",
             "rpm_ratio":"rpm_ratio", "secondary_phase_deg":"phase_deg", "secondary_rotation":"rotation"}
WAKE = {"wake_revolutions", "wake_steps_per_rev", "wake_core_R"}
LIMITS = ("min_thrust_N","max_power_W","max_abs_torque_Nm")
COLUMNS = ("thrust_N","power_W","torque_Nm","N_per_kW","T1_N","T2_N","Q1_Nm","Q2_Nm",
           "swing1_N","swing2_N","mean_CT","mean_CP","delta_thrust_N","delta_power_W",
           "tip_mach","steps","wake_drift","thrust_rms_N","torque_rms_Nm","thrust_peak_Hz","rank")


def design(case, plan):
    if not isinstance(plan, dict) or set(plan)-{"axes","wake",*LIMITS}:
        raise ValueError("Expected axes, optional wake and selection limits")
    axes = plan.get("axes")
    if not isinstance(axes, dict) or not 1 <= len(axes) <= 2:
        raise ValueError("Choose one or two different axes")
    wake = plan.get("wake", False)
    if type(wake) is not bool:
        raise ValueError("Study wake must be boolean")
    if set(axes) & set(SECONDARY) and len(case.stages()) != 2:
        raise ValueError("Enable the second rotor before sweeping its controls")
    if "rpm_ratio" in axes and "secondary_rpm" in axes:
        raise ValueError("Choose one lower speed mode")
    if not wake and set(axes) & (WAKE | {"secondary_phase_deg"}):
        raise ValueError("Phase and wake sampling studies require wake tracking")
    for key in LIMITS:
        if plan.get(key) is not None and number(plan[key],key)<0:
            raise ValueError("Use non-negative selection limits")
    for name, values in axes.items():
        if name not in PRIMARY | set(SECONDARY) | WAKE:
            raise ValueError(f"Unknown study variable {name}")
        if not isinstance(values,list) or not values:
            raise ValueError(f"Enter values for {name}")
        for v in values:
            x = number(v,name)
            if name in {"blade_count","secondary_blades","secondary_rotation","cells_per_radius",
                        "wake_steps_per_rev","wake_revolutions"} and not x.is_integer():
                raise ValueError(f"{name} requires whole numbers")
        if len(set(values)) != len(values):
            raise ValueError(f"Duplicate {name} values")
    size = math.prod(map(len, axes.values()))
    if size>10000:
        raise ValueError("Split studies larger than 10000 points into smaller files")
    return [dict(zip(axes, p)) for p in itertools.product(*axes.values())]


def point_case(case, inputs, wake):
    primary = {}
    second = dict(case.secondary or {})
    for key, value in inputs.items():
        name = SECONDARY.get(key, key)
        dest = second if key in SECONDARY else primary
        if key=="rpm_ratio":
            second.pop("rpm",None)
        if key=="secondary_rpm":
            second.pop("rpm_ratio",None)
        dest[name] = int(value) if name in {"blade_count","cells_per_radius","rotation",
                                           "wake_steps_per_rev","wake_revolutions"} else value
    return replace(case, secondary=second or None, wake_enabled=wake, **primary)


def stats(result, case, plan):
    mean = result["summary"]
    stages = result["stages"]
    info = dict(mean_CT=mean["CT"],mean_CP=mean["CP"],steps=mean["steps"],tip_mach=mean["tip_mach"])
    state, reasons = "eligible", []
    if not mean["converged"]:
        state, reasons = "unsettled", ["Mean field reached the step limit"]
    dynamic = result.get("wake")
    if dynamic:
        stages = dynamic["stages"]
        drift = max(max(s["thrust_drift"],s["torque_drift"]) for s in stages)
        info["wake_drift"] = drift
        report, _ = analyze(dynamic)
        prefix = "total_" if len(stages) > 1 else "R1_"
        thrust_ac = report["channels"][prefix+"thrust_N"]
        info.update(thrust_rms_N=thrust_ac["rms_ac"], thrust_peak_Hz=thrust_ac["peak_Hz"],
                    torque_rms_Nm=report["channels"][prefix+"torque_Nm"]["rms_ac"])
        if drift > .01:
            reasons.append("Wake turn averages changed by over 1%")
        if any(s["truncated"] for s in stages):
            reasons.append("A tip path left the domain")
        if any(s["polar_limited"] for s in stages):
            reasons.append("A blade reached a polar limit")
    if any(any(s["rings"]["polar_limited"]) for s in result["stages"]):
        reasons.append("Mean solution reached a polar limit")
    if any(any(0 <= p < .8 for p in s["rings"]["polar_confidence"]) for s in result["stages"]):
        reasons.append("Section polar confidence below 0.8")
    if any(min(s["rings"]["axial_m_s"]) < 0 for s in result["stages"]):
        reasons.append("Reversed flow at a disk")
    thrust = torque = power = 0.
    for i, (stage,(rotor,_)) in enumerate(zip(stages,case.stages(),strict=True),1):
        t = stage["mean_thrust_N"] if dynamic else stage["summary"]["thrust_N"]
        q = stage["mean_torque_Nm"] if dynamic else stage["summary"]["torque_Nm"]
        p = q*rotor.rotation*rotor.omega
        if t<=0 or p<=0:
            reasons.append(f"Rotor {i} outside powered operation")
        info.update({f"T{i}_N":t,f"Q{i}_Nm":q})
        if dynamic:
            info[f"swing{i}_N"] = stage["thrust_range_N"]
        thrust += t
        torque += q
        power += p
    info.update(thrust_N=thrust, power_W=power, torque_Nm=torque,
                N_per_kW=1000*thrust/power if power>0 else None)
    if reasons and state=="eligible":
        state = "review"
    for k, outside in zip(LIMITS, (lambda v: thrust<v, lambda v: power>v, lambda v: abs(torque)>v)):
        if plan.get(k) is not None and outside(plan[k]):
            reasons.append(k)
            if state=="eligible":
                state = "outside limits"
    return dict(**info, status=state, reason=" | ".join(reasons), warnings=" | ".join(result["warnings"]))


def compare(rows):
    """Delta from the first converged, review-free point. Rank eligible points only."""
    ok = [r for r in rows if r["status"]=="eligible"]
    for i,r in enumerate(sorted(ok,key=lambda r:(r["power_W"],-r["thrust_N"],r["point"])),1):
        r["rank"] = i
    base = next((r for r in rows if r["status"] in ("eligible","outside limits")),None)
    if base:
        for r in rows:
            if r["status"] in ("eligible","outside limits"):
                r["delta_power_W"] = r["power_W"]-base["power_W"]
                r["delta_thrust_N"] = r["thrust_N"]-base["thrust_N"]
    return base["point"] if base else None


def persist(out, doc):
    # Use temporary siblings so an interrupted run leaves readable checkpoints.
    files = {"comparison.csv":csv_text(doc["rows"])}
    if doc["sensitivity"]:
        files["sensitivity.csv"] = csv_text(doc["sensitivity"])
    files["study.json"] = json.dumps(doc,indent=2,allow_nan=False)+"\n"
    for name, body in files.items():
        tmp = out/(name+".tmp")
        tmp.write_text(body, encoding="utf-8", newline="\n")
        tmp.replace(out/name)


def study(case, plan, *, out=None, emit=None):
    points = design(case,plan)
    dynamic = plan.get("wake",False)
    rows = []
    doc = dict(schema="vortex.study/1",version=__version__,case=case.data(),plan=plan,rows=rows,
               sensitivity_axes=sensitivity_axes(plan), sensitivity=[], baseline=None,
               total=len(points),complete=False,basis="last turn" if dynamic else "steady")
    if out is not None:
        out.mkdir(parents=True,exist_ok=False)
    previous, solved = None, None
    for index,inputs in enumerate(points,1):
        row = dict(point=index, **inputs, status="failed",reason="",warnings="",**dict.fromkeys(COLUMNS))

        def notify(**payload):
            if emit:
                emit(point=index,total=len(points),**payload)

        notify(inputs=inputs)
        result = None
        try:
            c = point_case(case, inputs, dynamic)
            # A single cached mean covers adjacent clocking and wake refinement
            # points. Phase does not enter the steady disk equations.
            key = replace(c, secondary=({k:v for k,v in c.secondary.items() if k!="phase_deg"}
                          if c.secondary else None), wake_core_R=.04,wake_steps_per_rev=72,wake_revolutions=4)
            if key != previous:
                solved = Run(c).solve(lambda step,_:notify(step=step))
                previous = key
            stages = [dict(stage,phase_deg=rotor.phase_deg) for stage,(rotor,_) in
                      zip(solved["stages"],c.stages(),strict=True)]
            result = dict(solved,case=c.data(),stages=stages)
            if dynamic and solved["summary"]["converged"]:
                result["wake"] = simulate(result, progress=lambda i,k,n:notify(stage=i,step=k,steps=n))
            row.update(stats(result, c, plan))
            # Keep mismatched steady loads out of a wake comparison.
            if dynamic and not solved["summary"]["converged"]:
                row.update(dict.fromkeys(COLUMNS))
                row["steps"] = solved["summary"]["steps"]
        except (ValueError,ArithmeticError) as exc:
            row["reason"] = str(exc)
        if out is not None and result is not None:
            target = out/f"point-{index:03d}"
            target.mkdir()
            for filename,body in records(result).items():
                (target/filename).write_text(body,encoding="utf-8",newline="\n")
        rows.append(row)
        doc["complete"] = index==len(points)
        if doc["sensitivity_axes"]:
            # Do not bridge an unrun intermediate level in a partial checkpoint.
            if doc["complete"]:
                doc["sensitivity"] = changes(plan, rows)
        else:
            doc["baseline"] = compare(rows)
        if out is not None:
            persist(out,doc)
        notify(row=row)
    return doc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path,help="case.json or a saved study.json")
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--axis",nargs="+",action="append",metavar="VAR_OR_VALUE")
    parser.add_argument("--wake",action="store_true")
    parser.add_argument("--min-thrust",type=float)
    parser.add_argument("--max-power",type=float)
    parser.add_argument("--max-torque",type=float)
    args = parser.parse_args()
    try:
        data = json.loads(args.input.read_text(encoding="utf-8-sig"))
        saved = isinstance(data,dict) and data.get("schema")=="vortex.study/1"
        case = Case.parse(data.get("case") if saved else data)
        if saved:
            if args.axis or args.wake or any(v is not None for v in (args.min_thrust,args.max_power,args.max_torque)):
                raise ValueError("Supply a case file to override the study plan")
            plan = data.get("plan")
        else:
            axes = {key:list(map(float,values)) for key,*values in (args.axis or [])}
            if len(axes)!=len(args.axis or []):
                raise ValueError("Use distinct axes")
            plan = dict(axes=axes,wake=args.wake,min_thrust_N=args.min_thrust,
                        max_power_W=args.max_power,max_abs_torque_Nm=args.max_torque)

        def show(point,total,**event):
            if "row" in event:
                row = event["row"]
                print(f"[{point}/{total}] {row['status']} {row['reason']}",flush=True)

        result = study(case,plan,out=args.out,emit=show)
        best = next((r for r in result["rows"] if r["rank"]==1),None)
        if result["sensitivity_axes"]:
            matched = sum(p["status"] == "compared" for p in result["sensitivity"])
            print(f"Numerical sensitivity. Compared {matched} of {len(result['sensitivity'])} adjacent pairs.")
        else:
            print(f"Lowest eligible power at point {best['point']}" if best else "No eligible points")
        return 2 if any(r["status"] in ("failed","unsettled") for r in result["rows"]) else 0
    except (OSError,ValueError,ArithmeticError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    sys.exit(main())
