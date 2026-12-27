"""Trim both coaxial collectives for total thrust and signed net torque."""
import argparse
import json
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

from .case import Case, number
from .output import records
from .solver import Run


def balance(case, settings, progress=None):
    keys = {"control", "thrust_N", "torque_Nm", "thrust_tol_N", "torque_tol_Nm",
            "r1_low", "r1_high", "r2_low", "r2_high"}
    if (not isinstance(settings, dict) or set(settings) != keys
            or settings["control"] != "both_collectives"):
        raise ValueError("Specify both collective ranges, thrust and torque targets and tolerances")
    if len(case.stages()) != 2 or case.rotation == case.secondary_case().rotation:
        raise ValueError("Balancing requires two active counter-rotating rotors")

    def pair(a, b):
        return np.array([number(settings[k], k) for k in (a, b)], dtype=float)

    low = pair("r1_low", "r2_low")
    high = pair("r1_high", "r2_high")
    target = pair("thrust_N", "torque_Nm")
    tol = pair("thrust_tol_N", "torque_tol_Nm")
    if target[0] <= 0 or np.any(tol <= 0) or np.any(high <= low):
        raise ValueError("Use positive thrust and tolerances and increasing pitch limits")

    def candidate(x):
        return replace(case, collective_deg=float(x[0]),
                       secondary=dict(case.secondary, collective_deg=float(x[1])))

    # Validate the full pitch ranges with both links already independent.
    candidate(low)
    candidate(high)
    trials = []
    cache = {}

    def evaluate(x):
        key = tuple(x.tolist())
        if key in cache:
            return cache[key], None
        i = len(trials) + 1
        if i > 24:
            raise ValueError("Balance exceeded 24 trials. Review targets and bounds.")

        def monitor(step, _):
            if progress:
                progress(i, list(key), step)

        monitor(0, None)
        result = Run(candidate(x)).solve(monitor)
        s = result["summary"]
        if not s["converged"]:
            raise ValueError(f"Balance trial {i} hit the step limit. No solution accepted.")
        err = np.array([s["thrust_N"], s["torque_Nm"]]) - target
        with np.errstate(over="ignore"):
            scaled = err / tol
        if not np.isfinite(scaled).all():
            raise ValueError("Non-finite balance residual. Check target units and tolerances.")
        cache[key] = scaled
        trials.append(dict(trial=i, r1_deg=key[0], r2_deg=key[1], steps=s["steps"],
                           thrust_error_N=float(err[0]), torque_error_Nm=float(err[1]),
                           **{k:s[k] for k in ("thrust_N", "torque_Nm", "shaft_power_W")}))
        if np.max(np.abs(scaled)) <= 1:
            if any(min(t["summary"]["thrust_N"], t["summary"]["shaft_power_W"]) <= 0
                   for t in result["stages"]):
                raise ValueError("Both rotors must produce positive thrust and consume shaft power")
            result["trim"] = dict(settings=settings, initial_case=case.data(), trials=trials,
                                  setting=list(key), error=err.tolist(), model="steady disk")
            return scaled, result
        return scaled, None

    x = np.clip([case.collective_deg, case.secondary_case().collective_deg], low, high)
    residual, done = evaluate(x)
    while done is None:
        # Probe toward the more distant bound. Limit each perturbation to 0.2 degrees.
        jac = np.empty((2, 2))
        for j in range(2):
            probe = x.copy()
            upward = high[j] - x[j] >= x[j] - low[j]
            probe[j] = min(high[j], x[j]+.2) if upward else max(low[j], x[j]-.2)
            trial, done = evaluate(probe)
            if done is not None:
                return done
            jac[:, j] = (trial - residual) / (probe[j] - x[j])
        if not np.isfinite(jac).all() or np.linalg.cond(jac) > 1e9:
            raise ValueError("Pitch sensitivities are ill-conditioned. Check limits and tolerances.")
        step = np.linalg.solve(jac, -residual)
        for fraction in (1, .5, .25, .125, .0625):
            point = np.clip(x + fraction * step, low, high)
            trial, done = evaluate(point)
            if done is not None or np.max(np.abs(trial)) < np.max(np.abs(residual)):
                x, residual = point, trial
                break
        else:
            raise ValueError("Balance stalled within pitch limits. Review bounds and targets.")
    return done


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case")
    p.add_argument("--thrust", type=float, required=True, help="N")
    p.add_argument("--torque", type=float, default=0, help="N m")
    p.add_argument("--thrust-tol", type=float, default=1, help="N")
    p.add_argument("--torque-tol", type=float, default=.1, help="N m")
    for key in ("r1", "r2"):
        p.add_argument("--"+key, type=float, nargs=2, required=True, metavar=("MIN_DEG", "MAX_DEG"))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        settings = dict(control="both_collectives", thrust_N=args.thrust, torque_Nm=args.torque,
                        thrust_tol_N=args.thrust_tol, torque_tol_Nm=args.torque_tol,
                        r1_low=args.r1[0], r1_high=args.r1[1], r2_low=args.r2[0], r2_high=args.r2[1])
        result = balance(Case.read(args.case), settings,
                         lambda i,x,k: print(f"Trial {i} at {x}", flush=True) if not k else None)
        files = records(result)
        args.out.mkdir(parents=True)
        for key, value in files.items():
            (args.out/key).write_text(value, encoding="utf-8", newline="\n")
        print(json.dumps(result["trim"]["trials"][-1]))
    except (ValueError, ArithmeticError, OSError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
