"""Bounded direct search for minimum steady shaft power at required rotor thrust."""
import argparse
import json
import math
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from . import __version__
from .case import Case, number
from .output import csv_text, records
from .solver import Run
from .study import stats

GEOMETRY = {"root_chord_scale": 1., "tip_chord_scale": 1., "tip_twist_deg": 0.}
LIMITS = ("min_thrust_N", "max_power_W", "max_abs_torque_Nm", "max_tip_mach")


def setup(case, plan):
    if not isinstance(plan, dict) or set(plan) - {"bounds", "budget", "verify_cells_per_radius", *LIMITS}:
        raise ValueError("Expected bounds, budget and rotor limits")
    bounds = plan.get("bounds")
    budget = plan.get("budget", 24)
    grid = plan.get("verify_cells_per_radius")
    if grid is not None and (type(grid) is not int or not case.cells_per_radius < grid <= 40):
        raise ValueError("Verification grid must be finer than the search grid and at most 40 cells/R")
    if not isinstance(bounds, dict) or not bounds or type(budget) is not int or not 3 <= budget <= 256:
        raise ValueError("Use at least one variable and a budget of 3 to 256 evaluations")
    if number(plan.get("min_thrust_N"), "Minimum thrust") <= 0:
        raise ValueError("Use a positive minimum thrust")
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


def optimize(case, plan, *, emit=None, out=None):
    start, budget = setup(case, plan)
    bounds = plan["bounds"]
    history, seen = [], {}
    report = dict(schema="vortex.optimization/1", version=__version__, baseline=case.data(),
                  objective="Minimum total steady shaft power in W", plan=plan, rows=history,
                  best=None, best_case=None, complete=False, stop=None)
    if out:
        out.mkdir(parents=True, exist_ok=False)

    def checkpoint():
        if out:
            for name, body in (("optimization.json", json.dumps(report, indent=2, allow_nan=False)+"\n"),
                               ("trials.csv", csv_text(history))):
                tmp = out / (name+".tmp")
                tmp.write_text(body, encoding="utf-8", newline="\n")
                tmp.replace(out/name)

    best_result = None

    def evaluate(values):
        nonlocal best_result
        key = tuple(values.values())
        if key in seen:
            return seen[key]
        trial = len(history)+1
        row = dict(trial=trial, **values, status="failed", reason="", warnings="", violation=None,
                   thrust_N=None, power_W=None, torque_Nm=None, tip_mach=None, steps=None)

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
        except (ValueError, ArithmeticError) as exc:
            row["reason"] = str(exc)
        score = _score(row, plan)
        history.append(row)
        seen[key] = score
        if score[0] == 0 and (best_result is None or row["power_W"] < history[report["best"]-1]["power_W"]):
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
            check.update(stats(solved, fine, plan))
            _score(check, plan)
        except (ValueError, ArithmeticError) as exc:
            check.update(status="failed", reason=str(exc))
        report["verification"] = check
        if check["status"] == "eligible":
            report["best_case"], best_result = fine.data(), solved
        else:
            report["best"], report["best_case"], best_result = None, None, None
    if best_result is not None and out:
        target = out/"selected"
        target.mkdir()
        for name, body in records(best_result).items():
            (target/name).write_text(body, encoding="utf-8", newline="\n")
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
    except (ValueError, OSError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
