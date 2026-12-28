"""Trim one control against converged steady thrust or signed shaft torque."""
import argparse
import json
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from .case import Case, number
from .output import records
from .solver import Run


def adjust(case, control, value):
    if control in ("rpm","collective_deg"):
        return replace(case, **{control:value})
    if control not in ("secondary_rpm", "secondary_collective_deg") or len(case.stages()) != 2:
        raise ValueError("Secondary trim requires two active rotors")
    secondary = dict(case.secondary)
    if control == "secondary_rpm":
        secondary.pop("rpm_ratio", None)
    secondary[control.removeprefix("secondary_")] = value
    return replace(case, secondary=secondary)


def trim(case, settings, progress=None, *, elastic=None):
    if elastic is not None:
        from .elastic import ElasticRun
    if isinstance(settings, dict) and settings.get("control") == "both_collectives":
        from .balance import balance
        return balance(case, settings, progress)
    keys = {"control","metric","target","low","high","tolerance"}
    if not isinstance(settings, dict) or set(settings) != keys:
        raise ValueError("Specify control, metric, target, low, high and tolerance")
    control, metric = settings["control"], settings["metric"]
    if control not in ("rpm","collective_deg","secondary_rpm","secondary_collective_deg"):
        raise ValueError("Unknown trim control")
    if metric not in ("thrust_N","torque_Nm"):
        raise ValueError("Trim total thrust_N or signed torque_Nm")
    lo, hi, target, tol = (number(settings[k],k) for k in ("low","high","target","tolerance"))
    if lo >= hi or tol <= 0:
        raise ValueError("Trim needs increasing bounds and a positive absolute tolerance")
    # Validate both endpoints before running any CFD.
    adjust(case, control, lo)
    adjust(case, control, hi)
    trials = []

    def evaluate(x):
        candidate = adjust(case, control, x)
        index = len(trials)+1

        def monitor(step, _):
            if progress:
                progress(index, x, step)
        monitor(0, None)
        solver = Run(candidate) if elastic is None else ElasticRun(candidate,elastic)
        result = solver.solve(monitor)
        s = result["summary"]
        if not s["converged"]:
            raise ValueError(f"Trim trial {index} at {x:g} hit the step limit. No solution accepted.")
        error = s[metric]-target
        trials.append({"trial":index, "setting":x, "error":error, "steps":s["steps"],
                       **{k:s[k] for k in ("thrust_N","torque_Nm","shaft_power_W")}})
        if abs(error) <= tol:
            result["trim"] = dict(settings=settings, initial_case=case.data(), trials=trials,
                                  setting=x, error=error, model="steady disk" if elastic is None else "elastic disk")
            return error, result
        return error, None

    left, done = evaluate(lo)
    if done:
        return done
    right, done = evaluate(hi)
    if done:
        return done
    if left*right >= 0:
        raise ValueError(f"Target outside bracket. Endpoint {metric} values were "
                         f"{left+target:.6g} and {right+target:.6g}.")
    for _ in range(18):
        # Safeguarded secant keeps the new sample off either endpoint.
        x = lo + (hi-lo)*min(.85, max(.15, -left/(right-left)))
        error, done = evaluate(x)
        if done:
            return done
        if error*left < 0:
            hi, right = x, error
        else:
            lo, left = x, error
    raise ValueError("Trim did not reach tolerance in 20 trials. Check discretization and bounds.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("--control", choices=["rpm","collective_deg","secondary_rpm","secondary_collective_deg"],
                        required=True)
    parser.add_argument("--metric", choices=["thrust_N","torque_Nm"], default="thrust_N")
    parser.add_argument("--target", type=float, required=True)
    parser.add_argument("--bounds", type=float, nargs=2, required=True)
    parser.add_argument("--tolerance", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        settings = dict(control=args.control, metric=args.metric, target=args.target, low=args.bounds[0],
                        high=args.bounds[1], tolerance=args.tolerance)
        result = trim(Case.read(args.case), settings,
                      lambda i,x,k: print(f"Trial {i} at {x:.6g}",flush=True) if not k else None)
        args.out.mkdir(parents=True)
        for key,value in records(result).items():
            (args.out/key).write_text(value, encoding="utf-8", newline="\n")
        print(json.dumps(result["trim"]["trials"][-1]))
    except (ValueError, ArithmeticError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
