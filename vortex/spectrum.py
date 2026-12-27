"""Common-time load spectra from a sampled tip-filament history."""
import math

import numpy as np

METRICS = {"thrust_N": "N", "torque_Nm": "N m", "power_W": "W"}


def spectrum(samples, dt):
    """One-sided peak amplitudes. The mean is reported separately from the AC bins."""
    values = np.asarray(samples, dtype=float)
    if (values.ndim != 1 or len(values) < 2 or not np.isfinite(values).all()
            or not math.isfinite(dt) or dt <= 0):
        raise ValueError("Expected a finite load history and positive time step")
    mean = float(np.mean(values))
    centered = values - mean
    amplitude = np.abs(np.fft.rfft(centered))[1:] / len(values)
    amplitude *= 2
    if len(values) % 2 == 0:
        amplitude[-1] *= .5
    peak = int(np.argmax(amplitude))
    flat = np.ptp(values) <= 32*np.finfo(float).eps * np.max(np.abs(values))
    if flat:
        amplitude.fill(0)
    return dict(mean=mean, minimum=float(values.min()), maximum=float(values.max()),
                rms_ac=0. if flat else float(np.sqrt(np.mean(centered**2))),
                peak_to_peak=float(np.ptp(values)),
                peak_Hz=None if flat else (peak + 1)/(len(values)*dt),
                peak_amplitude=float(amplitude[peak]), amplitude=amplitude.tolist())


def analyze(wake):
    """Use a shared tail of whole primary turns for all stages and assembly totals."""
    dt, steps, revs = wake["dt_s"], wake["steps_per_rev"], wake["revolutions"]
    turns = revs // 2
    n = turns * steps
    length = revs * steps + 1
    if n < 2 or not wake["stages"] or not math.isfinite(dt) or dt <= 0:
        raise ValueError("Expected a sampled wake with at least two turns")
    duration = n * dt
    channels, warnings, markers = {}, [], []
    totals = {k: np.zeros(length) for k in METRICS}
    times = np.arange(length) * dt

    def channel(name, stage, metric, values):
        data = spectrum(values[-n:], dt)
        unit = METRICS.get(metric, "N m" if metric.endswith("_Nm") else "N")
        channels[name] = dict(stage=stage, metric=metric, unit=unit, **data)

    for stage in wake["stages"]:
        i = stage["stage"]
        rows = stage["history"]
        if len(rows) != length or not np.allclose([h["time_s"] for h in rows], times, rtol=1e-10, atol=1e-13):
            raise ValueError("Wake histories must use the same uniform time grid")
        if max(stage["thrust_drift"], stage["torque_drift"]) > .01:
            warnings.append(f"R{i} turn averages changed by over 1%. Extend the wake run.")
        if stage["truncated"]:
            warnings.append(f"R{i} tip path left the interpolation domain.")
        if stage["polar_limited"]:
            warnings.append(f"R{i} exceeded section data limits.")
        for kind, hz in [("passage", stage["blade_passage_Hz"]),
                         *(("encounter", f) for f in stage["encounter_Hz"])]:
            cycles = hz * duration
            markers.append(dict(stage=i, kind=kind, Hz=hz, cycles=cycles))
            if hz <= 0:
                continue
            if hz >= .5 / dt:
                warnings.append(f"R{i} {kind} reaches or exceeds Nyquist. Increase steps per turn.")
            elif cycles < 2:
                warnings.append(f"R{i} {kind} spans less than two cycles. Increase turns.")
            elif not math.isclose(cycles, round(cycles), abs_tol=1e-9):
                warnings.append(f"R{i} {kind} falls between bins. Expect spectral leakage.")
        blade_keys = [k for k in rows[0] if k.startswith("blade_") and k.endswith(("_N", "_Nm"))]
        for metric in [*METRICS, *blade_keys]:
            values = np.array([row[metric] for row in rows], dtype=float)
            if metric in totals:
                totals[metric] += values
            channel(f"R{i}_{metric}", i, metric, values)
    if len(wake["stages"]) > 1:
        for metric, values in totals.items():
            channel("total_"+metric, 0, metric, values)
    report = dict(schema="vortex.wake-spectrum/1", dt_s=dt, primary_turns=turns, samples=n,
                  first_index=length-n, duration_s=duration, resolution_Hz=1/duration,
                  primary_Hz=1/(steps*dt), nyquist_Hz=.5/dt, markers=markers,
                  frequency_Hz=(np.arange(1, n//2+1)/duration).tolist(),
                  convention="Mean removed, rectangular window, one-sided peak amplitudes",
                  channels=channels, warnings=warnings)
    return report, totals


def files(wake):
    import json
    from .fatigue import files as fatigue_files
    from .output import csv_text

    report, totals = analyze(wake)
    fatigue = fatigue_files(wake, report)
    bins = [dict(frequency_Hz=f, primary_order=f/report["primary_Hz"],
                 **{name:s["amplitude"][k] for name,s in report["channels"].items()})
            for k,f in enumerate(report["frequency_Hz"])]
    combined = [dict(time_s=h["time_s"], **{key:values[k] for key,values in totals.items()})
                for k,h in enumerate(wake["stages"][0]["history"])]
    return {**fatigue, "wake-spectrum.json":json.dumps(report,allow_nan=False)+"\n",
            "wake-spectrum.csv":csv_text(bins), "loads-total.csv":csv_text(combined)}
