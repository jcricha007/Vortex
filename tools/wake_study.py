"""Report numerical sensitivity and optionally compare aligned external blade-tip paths."""
import argparse
import csv
from pathlib import Path

import numpy as np

from vortex.case import Case
from vortex.solver import Run
from vortex.wake import simulate


def errors(wake, radius, reference):
    """Expected SI age and normalized distance downstream from the primary plane."""
    with reference.open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError("Empty trajectory reference")
    differences = []
    for row in rows:
        i = int(row["stage"])
        if not 1 <= i <= len(wake["stages"]):
            raise ValueError("Unknown reference stage")
        xyz = np.array(wake["stages"][i-1]["tip_path_m"])/radius
        times = np.arange(len(xyz))*wake["dt_s"]
        t = float(row["age_s"])
        if not 0 <= t <= times[-1]+1e-12:
            raise ValueError("Trajectory comparison requires overlapping wake ages")
        differences.append([np.interp(t, times, np.linalg.norm(xyz[:, :2], axis=1))-float(row["r_R"]),
                            np.interp(t, times, xyz[:,2])-float(row["z_R"])])
    if not np.isfinite(differences).all():
        raise ValueError("Non-finite trajectory reference")
    return np.sqrt(np.mean(np.square(differences), axis=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case")
    p.add_argument("--reference", type=Path)
    args = p.parse_args()
    case = Case.read(args.case)
    mean = Run(case).solve()
    print("steps/rev turns stage thrust_N torque_Nm swing_N thrust_drift")
    for n, rev in [(36,4),(72,4),(144,4),(288,4),(144,6),(144,8)]:
        wake = simulate(mean, n, rev)
        for s in wake["stages"]:
            print(n, rev, s["stage"], *(round(s[k],6) for k in
                  ("mean_thrust_N","mean_torque_Nm","thrust_range_N","thrust_drift")))
        if args.reference:
            print("path RMS error r/R and z/R", errors(wake, case.radius_m, args.reference))
