"""Matched changes along numerical axes of an operating study."""

NUMERICAL = {"cells_per_radius", "domain_scale", "wake_steps_per_rev",
             "wake_revolutions", "wake_core_R"}
COMPARABLE = {"eligible", "outside limits"}
METRICS = ("thrust_N", "power_W", "torque_Nm", "mean_CT", "mean_CP", "thrust_rms_N",
           "torque_rms_Nm", "thrust_peak_Hz", "swing1_N", "swing2_N")


def sensitivity_axes(plan):
    return [key for key, values in plan["axes"].items() if key in NUMERICAL and len(values) > 1]


def changes(plan, rows):
    """Compare adjacent levels along one axis at a time, including blocked neighbors."""
    pairs = []
    for axis in sensitivity_axes(plan):
        fixed = next((k for k in plan["axes"] if k != axis), None)
        groups = {}
        for row in rows:
            groups.setdefault(row.get(fixed), []).append(row)
        for value, group in groups.items():
            ordered = sorted(group, key=lambda row: row[axis])
            for a, b in zip(ordered, ordered[1:]):
                flags = [f"#{p['point']} {p['status']}" for p in (a,b)
                         if p["status"] not in COMPARABLE]
                pair = dict(axis=axis, fixed_axis=fixed, fixed_value=value, from_point=a["point"],
                            to_point=b["point"], from_value=a[axis], to_value=b[axis],
                            status=" | ".join(flags) or "compared")
                for metric in METRICS:
                    x, y = a.get(metric), b.get(metric)
                    delta = None if flags or x is None or y is None else y - x
                    pair["delta_"+metric] = delta
                    if metric in ("thrust_N", "power_W"):
                        pair[metric+"_change_pct"] = 100*delta/abs(x) if x and delta is not None else None
                pairs.append(pair)
    return pairs
