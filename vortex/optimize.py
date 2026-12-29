"""Bounded direct search for minimum steady shaft power at required rotor thrust."""
import argparse
import json
import math
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from . import __version__
from .case import MAX_CELLS, Case, number
from .output import csv_text, records
from .solver import Run
from .study import stats
from .trim import trim
from . import envelope

GEOMETRY = {"root_chord_scale": 1., "tip_chord_scale": 1., "tip_twist_deg": 0.}
LIMITS = ("min_thrust_N", "max_power_W", "max_abs_torque_Nm", "max_tip_mach")


def setup(case, plan):
    fields = {"bounds", "budget", "verify_cells_per_radius", "match_thrust", "uncertainty", "envelope", *LIMITS}
    plan = envelope.prepare(case,plan)
    if not isinstance(plan, dict) or set(plan) - fields:
        raise ValueError("Expected bounds, budget and rotor limits")
    bounds = plan.get("bounds")
    budget = plan.get("budget", 24)
    grid = plan.get("verify_cells_per_radius")
    if grid is not None and (type(grid) is not int or not case.cells_per_radius < grid <= MAX_CELLS):
        raise ValueError("Verification grid must be finer than the search grid and at most 60 cells/R")
    if not isinstance(bounds, dict) or not bounds or type(budget) is not int or not 3 <= budget <= 256:
        raise ValueError("Use at least one variable and a budget of 3 to 256 evaluations")
    if number(plan.get("min_thrust_N"), "Minimum thrust") <= 0:
        raise ValueError("Use a positive minimum thrust")
    if "match_thrust" in plan:
        match = plan["match_thrust"]
        if (not isinstance(match, dict) or set(match) != {"bounds_deg", "tolerance_N"}
                or not isinstance(match["bounds_deg"], list) or len(match["bounds_deg"]) != 2):
            raise ValueError("Matching thrust needs two collective bounds_deg and tolerance_N")
        lo, hi = (number(x, "Matching collective") for x in match["bounds_deg"])
        if not -60 <= lo < hi <= 60:
            raise ValueError("Use increasing collective bounds from -60 to 60 degrees")
        if not 0 < number(match["tolerance_N"], "Thrust tolerance") < plan["min_thrust_N"]:
            raise ValueError("Use a positive matching tolerance smaller than the required thrust")
    if "uncertainty" in plan:
        from .uncertainty import scenarios
        scenarios(case,plan)
    for key in LIMITS[1:]:
        if plan.get(key) is not None and number(plan[key], key) < 0:
            raise ValueError("Use nonnegative limits")
    initial = dict(rpm=case.rpm, collective_deg=case.collective_deg, **GEOMETRY)
    if len(case.stages()) == 2:
        initial.update(spacing_R=case.secondary["spacing_R"],
                       secondary_collective_deg=case.secondary_case().collective_deg)
    for key, pair in bounds.items():
        if key not in initial or not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"Unknown variable or invalid bounds for {key}")
        lo, hi = (number(x, key) for x in pair)
        if not lo <= initial[key] <= hi or lo == hi:
            raise ValueError(f"Bounds for {key} must span the initial value {initial[key]:g}")
        if (key in ("rpm", "spacing_R") or key.endswith("_scale")) and lo <= 0:
            raise ValueError(f"Use positive bounds for {key}")
    return {key: initial[key] for key in sorted(bounds)}, budget


def candidate(case, values):
    """Interpolate chord multipliers and additive twist at the original stations."""
    root = values.get("root_chord_scale", 1.)
    tip = values.get("tip_chord_scale", 1.)
    twist = values.get("tip_twist_deg", 0.)
    sections = []
    for radius, chord, angle in case.sections:
        span = max(0., (radius-case.root)/(1-case.root))
        sections.append((radius, chord*(root+(tip-root)*span), angle+twist*span))
    second = dict(case.secondary or {})
    if second:
        # Keep the lower geometry and collective fixed even if inherited from R1.
        second.setdefault("sections", case.sections)
        second.setdefault("collective_deg", case.collective_deg)
        if "secondary_collective_deg" in values:
            second["collective_deg"] = values["secondary_collective_deg"]
        if "spacing_R" in values:
            second["spacing_R"] = values["spacing_R"]
    return replace(case, sections=sections, rpm=values.get("rpm", case.rpm),
                   collective_deg=values.get("collective_deg", case.collective_deg),
                   secondary=second or None, wake_enabled=False)


def _score(row, plan):
    # Never reward an untrusted solve. Before feasibility, prioritize relative
    # constraint violation. Among feasible points compare physical shaft power.
    if row["status"] not in ("eligible", "outside limits"):
        return (2, math.inf, math.inf)
    violation = 0.
    for key, actual in zip(LIMITS, (row["thrust_N"], row["power_W"], abs(row["torque_Nm"]), row["tip_mach"])):
        limit = plan.get(key)
        if limit is None:
            continue
        excess = limit-actual if key == "min_thrust_N" else actual-limit
        violation += max(0., excess)/max(limit, 1e-9)
        if key == "max_tip_mach" and excess > 0:
            row.update(status="outside limits", reason=(row["reason"]+" | "+key).strip(" |"))
    row["violation"] = violation
    return (int(violation > 0), violation, row["power_W"])


def _write_run(target, result):
    target.mkdir(parents=True)
    for name, body in records(result).items():
        (target/name).write_text(body, encoding="utf-8", newline="\n")


def _compare(case, report, emit, out):
    """Diagnostic re-trim only. Never change the search winner or its constraints."""
    plan = report["plan"]
    match = plan["match_thrust"]
    target, tol = plan["min_thrust_N"], match["tolerance_N"]
    grid = plan.get("verify_cells_per_radius") or case.cells_per_radius
    check = dict(status="withheld", target_N=target, tolerance_N=tol, cells_per_radius=grid,
                 points={}, reason="", saving_W=None, saving_percent=None)
    if report["best"] is None:
        return dict(check, reason="No eligible design selected")
    lo, hi = match["bounds_deg"]
    # Half the pair tolerance on each side bounds the mismatch between designs.
    settings = dict(control="collective_deg", metric="thrust_N", target=target,
                    low=lo, high=hi, tolerance=tol/2)
    limits = dict(plan, min_thrust_N=target-tol/2)
    solved = {}
    for label, original in [("baseline", case), ("selected", Case.parse(report["best_case"]))]:
        def monitor(trial, value, step):
            if emit:
                emit(matching=label, trial=trial, collective_deg=value, step=step)

        try:
            # Materialize any inherited lower pitch before changing the primary.
            design = replace(candidate(original, {}), cells_per_radius=grid)
            result = trim(design, settings, monitor)
            actual = Case.parse(result["case"])
            row = stats(result, actual, limits)
            _score(row, limits)
            row.update(rpm=actual.rpm, collective_deg=actual.collective_deg,
                       error_N=row["thrust_N"]-target, trials=result["trim"]["trials"])
            if len(actual.stages()) == 2:
                lower = actual.secondary_case()
                row.update(secondary_rpm=lower.rpm, secondary_collective_deg=lower.collective_deg)
            check["points"][label] = row
            if row["status"] != "eligible":
                return dict(check, reason=f"{label} — {row['reason'] or row['status']}")
            if abs(row["error_N"]) > tol/2:
                return dict(check, reason=f"{label} missed the matching tolerance")
            solved[label] = result
        except (ValueError, ArithmeticError) as exc:
            return dict(check, reason=f"{label} — {exc}")
    base, selected = check["points"]["baseline"], check["points"]["selected"]
    saving = base["power_W"]-selected["power_W"]
    gap = abs(base["thrust_N"]-selected["thrust_N"])
    if gap > tol:
        return dict(check, reason="Thrust difference exceeds the matching tolerance")
    if out:
        for label, result in solved.items():
            _write_run(out/"matched"/label, result)
    return dict(check, status="matched", mismatch_N=gap, saving_W=saving,
                saving_percent=100*saving/base["power_W"])


def optimize(case, plan, *, emit=None, out=None):
    plan = envelope.prepare(case,plan)
    start, budget = setup(case, plan)
    bounds = plan["bounds"]
    history, seen = [], {}
    report = dict(schema="vortex.optimization/1", version=__version__, baseline=case.data(),
                  objective="Minimum total steady shaft power in W", plan=plan, rows=history,
                  best=None, best_case=None, complete=False, stop=None)
    robust = "envelope" in plan
    objective = "power_upper_W" if robust else "power_W"
    if robust:
        report.update(objective="Minimum worst-case upper power in W at fixed controls",
                      operating_points=[])
    if out:
        out.mkdir(parents=True, exist_ok=False)

    def checkpoint():
        if out:
            files = [("optimization.json", json.dumps(report, indent=2, allow_nan=False)+"\n"),
                     ("trials.csv", csv_text(history))]
            if report.get("operating_points"):
                files.append(("operating-points.csv",csv_text(report["operating_points"])))
            for name, body in files:
                tmp = out / (name+".tmp")
                tmp.write_text(body, encoding="utf-8", newline="\n")
                tmp.replace(out/name)

    best_result = None

    def score_design(design,measures,row,verification=False):
        if not robust:
            return _score(row,plan)
        def solve(state,progress):
            return stats(Run(state).solve(progress),state,plan)
        return envelope.evaluate(design,measures,plan,row,report,solve,_score,emit,verification)

    def evaluate(values):
        nonlocal best_result
        key = tuple(values.values())
        if key in seen:
            return seen[key]
        trial = len(history)+1
        row = dict(trial=trial, **values, status="failed", reason="", warnings="", violation=None,
                   thrust_N=None, power_W=None, torque_Nm=None, tip_mach=None, steps=None)
        if robust:
            row.update(power_upper_W=None,thrust_lower_N=None,power_condition=None,thrust_condition=None)

        def progress(step, _):
            if emit:
                emit(trial=trial, budget=budget, step=step, best=report["best"])

        progress(0, None)
        try:
            design = candidate(case, values)
            result = Run(design).solve(progress)
            measures = stats(result, design, plan)
            for k in row.keys() & measures.keys():
                row[k] = measures[k]
            score = score_design(design,measures,row)
        except (ValueError, ArithmeticError) as exc:
            row.update(status="failed",reason=str(exc))
            score = (2,math.inf,math.inf)
        history.append(row)
        seen[key] = score
        if score[0] == 0 and (best_result is None or row[objective] < history[report["best"]-1][objective]):
            report["best"], report["best_case"], best_result = trial, design.data(), result
        if emit:
            emit(row=row, best=report["best"], budget=budget)
        checkpoint()
        return score

    center = start
    score = evaluate(center)
    step = .5
    while len(history) < budget and step >= 1/128:
        winner, best_score = center, score
        for name in start:
            lo, hi = bounds[name]
            for sign in (-1, 1):
                value = min(hi, max(lo, center[name]+sign*(hi-lo)*step))
                trial = dict(center, **{name: value})
                rank = evaluate(trial)
                if rank < best_score:
                    winner, best_score = trial, rank
                if len(history) == budget:
                    break
            if len(history) == budget:
                break
        if winner is center:
            step *= .5
        center, score = winner, best_score
    report["stop"] = "budget" if len(history) == budget else "step threshold"
    grid = plan.get("verify_cells_per_radius")
    if best_result is not None and grid is not None:
        check = dict(trial=report["best"], cells_per_radius=grid, status="failed", reason="")
        def monitor(step, _):
            if emit:
                emit(verification=grid, step=step, best=report["best"])
        monitor(0, None)
        try:
            fine = replace(Case.parse(report["best_case"]), cells_per_radius=grid)
            solved = Run(fine).solve(monitor)
            measures = stats(solved,fine,plan)
            check.update(measures)
            score_design(fine,measures,check,True)
        except (ValueError, ArithmeticError) as exc:
            check.update(status="failed", reason=str(exc))
        report["verification"] = check
        if check["status"] == "eligible":
            report["best_case"], best_result = fine.data(), solved
        else:
            report["best"], report["best_case"], best_result = None, None, None
    if best_result is not None and out:
        _write_run(out/"selected", best_result)
    if "match_thrust" in plan:
        checkpoint()
        report["matched_thrust"] = _compare(case, report, emit, out)
        if "uncertainty" in plan:
            from .uncertainty import assess
            checkpoint()
            sensitivity = assess(case,report,emit)
            report["uncertainty"] = sensitivity
            if out:
                (out/"sensitivity.csv").write_text(csv_text(sensitivity["rows"]),encoding="utf-8",newline="\n")
    report["complete"] = True
    checkpoint()
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("plan", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        plan = json.loads(args.plan.read_text(encoding="utf-8-sig"))
        report = optimize(Case.read(args.case), plan, out=args.out)
        print(len(report["rows"]), "search trials.", "Selected trial "+str(report["best"])
              if report["best"] else "No design selected. Inspect optimization.json.")
        if report.get("operating_points") and report["best"]:
            best = report.get("verification") or report["rows"][report["best"]-1]
            print(f"Lower thrust {best['thrust_lower_N']:.6g} N, upper power {best['power_upper_W']:.6g} W.")
        if "matched_thrust" in report:
            match = report["matched_thrust"]
            if match["status"] == "matched":
                print(f"At {match['target_N']:g} N, baseline minus selected shaft power "
                      f"{match['saving_W']:.6g} W ({match['saving_percent']:.5g}%).")
            else:
                print("Equal-thrust comparison withheld.", match["reason"])
        if "uncertainty" in report:
            status = report["uncertainty"]
            print("Sensitivity",status["status"],status["lower_W"],status["upper_W"],"W")
    except (ValueError, OSError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
