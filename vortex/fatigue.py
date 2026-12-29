"""Finite-record rainflow counts for rotating blade-root load histories."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

import numpy as np


def rainflow(samples):
    """Yield (start index, end index, range, mean, weight). Keep residual half cycles."""
    v = np.asarray(samples, float)
    if v.ndim != 1 or len(v) < 2 or not np.isfinite(v).all():
        raise ValueError("Provide a finite load history")
    if np.ptp(v) <= 32*np.finfo(float).eps * np.max(np.abs(v)):
        return
    # Keep the last sample on each plateau. Count reversals in acquisition order.
    distinct = np.r_[np.flatnonzero(np.diff(v)), len(v)-1]
    direction = np.sign(np.diff(v[distinct]))
    reversals = distinct[np.r_[True, direction[1:] != direction[:-1], True]]

    def cycle(i, j, weight):
        return int(i), int(j), float(abs(v[i]-v[j])), float((v[i]+v[j])/2), weight

    stack = []
    for k in reversals:
        stack.append(k)
        while len(stack) >= 3:
            a, b, c = stack[-3:]
            if abs(v[c]-v[b]) < abs(v[b]-v[a]):
                break
            if len(stack) == 3:
                yield cycle(a, b, .5)
                stack.pop(0)
            else:
                yield cycle(a, b, 1.)
                del stack[-3:-1]
    for i, j in zip(stack, stack[1:]):
        yield cycle(i, j, .5)


def equivalent(cycles, slope, count):
    """Load range producing the same range-power sum over count cycles."""
    if not (math.isfinite(slope) and slope >= 1 and math.isfinite(count) and count > 0):
        raise ValueError("Use a finite slope of at least 1 and a positive reference cycle count")
    peak = max((c[2] for c in cycles), default=0.)
    if not peak:
        return 0.
    return peak * (math.fsum(c[4]*(c[2]/peak)**slope for c in cycles)/count)**(1/slope)


def files(wake, spectrum, slope=None, reference_cycles=None):
    """Attach cycle summaries to matching channels and export every counted reversal."""
    first = spectrum["first_index"] - 1
    out = dict(schema="vortex.root-cycles/1", first_index=first,
               duration_s=spectrum["duration_s"], primary_turns=spectrum["primary_turns"],
               convention="Air on blade at active root in rotating axes. Residues count as half cycles.",
               warnings=list(spectrum["warnings"]), channels={})
    if slope is not None:
        out.update(slope=slope, reference_cycles=reference_cycles)
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["stage", "blade", "component", "unit", "start_s", "end_s",
                     "range", "mean", "count"])
    for name, channel in spectrum["channels"].items():
        metric = channel["metric"]
        if "_root_" not in metric:
            continue
        stage = channel["stage"]
        rows = wake["stages"][stage-1]["history"]
        samples = [row[metric] for row in rows[first:]]
        cycles = list(rainflow(samples))
        blade, component = metric.split("_", 3)[1::2]
        total = sum(c[4] for c in cycles)
        peak = max((c[2] for c in cycles), default=0.)
        summary = dict(component=component, unit=channel["unit"], cycles=total,
                       half_cycles=sum(c[4] == .5 for c in cycles), max_range=peak)
        if slope is not None:
            summary["equivalent_range"] = equivalent(cycles, slope, reference_cycles)
        channel["rainflow"] = summary
        out["channels"][name] = summary
        for a, b, span, mean, weight in cycles:
            writer.writerow([stage, blade, component, channel["unit"], rows[first+a]["time_s"],
                             rows[first+b]["time_s"], span, mean, weight])
    if not out["channels"]:
        return {}
    return {"root-cycles.csv": stream.getvalue(),
            "root-fatigue.json": json.dumps(out, indent=2, allow_nan=False)+"\n"}


def main():
    from .spectrum import analyze

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path, help="wake run folder")
    p.add_argument("--slope", type=float, required=True, help="explicit load-range exponent")
    p.add_argument("--cycles", type=float, required=True, help="reference cycle count")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        wake = json.loads((args.run / "wake.json").read_text(encoding="utf-8"))
        result = files(wake, analyze(wake)[0], args.slope, args.cycles)
        if not result:
            raise ValueError("Rerun wake tracking to obtain blade-root histories")
        args.out.mkdir(parents=True)
        for name, text in result.items():
            (args.out/name).write_text(text, encoding="utf-8")
    except (ValueError, OSError, KeyError, ArithmeticError, TypeError, IndexError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
