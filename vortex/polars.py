"""Section coefficient grids shared by the actuator disk and the wake solver."""
import csv
import hashlib
import io
import itertools
import math

import numpy as np


HEADER = ["radius_fraction", "reynolds", "mach", "alpha_deg", "cl", "cd"]
LIMITS = [(0, 1), (1, 1e9), (0, 2), (-180, 180), (-10, 10), (0, 10), (0, 1)]


def read_grid(text, source):
    reader = csv.reader(io.StringIO(text.lstrip("\ufeff")), strict=True)
    columns = next(reader, [])
    if columns not in (HEADER, HEADER + ["confidence"]):
        raise ValueError("Expected " + ",".join(HEADER) + " and optional confidence")
    rows = []
    for row in reader:
        if len(row) != len(columns):
            raise ValueError(f"Wrong column count on polar line {reader.line_num}")
        rows.append(tuple(map(float, row)))
    return PolarGrid({"source": source, "rows": rows}).data


class PolarGrid:
    def __init__(self, data):
        if not isinstance(data, dict) or set(data) - {"source", "rows", "sha256"}:
            raise ValueError("Invalid polar grid")
        rows, source = data.get("rows"), data.get("source")
        if not isinstance(source, str) or not source.strip() or len(source) > 300:
            raise ValueError("Supply a polar data source or generator version")
        if not isinstance(rows, (list, tuple)) or not 2 <= len(rows) <= 32768:
            raise ValueError("Expected 2 to 32768 polar rows")
        normalized = []
        for row in rows:
            if (not isinstance(row, (list, tuple)) or len(row) not in (6, 7)
                    or len(row) != len(rows[0]) or any(
                        type(v) not in (int, float) or not lo <= v <= hi
                        for v, (lo, hi) in zip(row, LIMITS))):
                raise ValueError("Invalid polar coordinates or coefficients")
            normalized.append(tuple(map(float, row)))
        normalized.sort()
        a = np.asarray(normalized, dtype="<f8")
        axes = [np.unique(column) for column in a.T[:4]]
        shape = tuple(map(len, axes))
        if (shape[-1] < 2 or math.prod(shape) != len(a)
                or len(set(row[:4] for row in normalized)) != len(a)):
            raise ValueError("Polar rows must form a complete grid without duplicate coordinates")
        digest = hashlib.sha256(a.tobytes()).hexdigest()
        if data.get("sha256", digest) != digest:
            raise ValueError("Polar grid does not match its stored fingerprint")
        self.data = {"rows": tuple(normalized), "source": source, "sha256": digest}
        self.axes = axes
        self.axes[1] = np.log(axes[1])
        self.values = a[:, 4:].reshape(*shape, -1)

    def evaluate(self, span, reynolds, mach, alpha_deg):
        queries = np.broadcast_arrays(span, np.log(np.maximum(reynolds, 1e-20)), mach, alpha_deg)
        limited = np.zeros(queries[0].shape, dtype=bool)
        options = []
        for axis, q in zip(self.axes, queries):
            if len(axis) == 1:
                options.append([(np.zeros_like(q, dtype=int), 1.)])
                continue
            limited |= (q < axis[0]) | (q > axis[-1])
            left = np.searchsorted(axis, q).clip(1, len(axis)-1) - 1
            t = np.clip((q-axis[left])/(axis[left+1]-axis[left]), 0., 1.)
            options.append([(left, 1-t), (left+1, t)])
        out = np.zeros(limited.shape + (self.values.shape[-1],))
        for corner in itertools.product(*options):
            ix, weights = zip(*corner)
            out += self.values[ix] * np.expand_dims(math.prod(weights), -1)
        confidence = out[..., 2] if out.shape[-1] == 3 else np.full(limited.shape, -1.)
        return out[..., 0], out[..., 1], limited, confidence


def _interval(axis, x):
    j = np.searchsorted(axis, x).clip(1, len(axis)-1) - 1
    weight = ((x-axis[j])/(axis[j+1]-axis[j])).clip(0., 1.)
    return j, weight[..., None], (x < axis[0]) | (x > axis[-1])


class StripLookup:
    """Pre-interpolate fixed annulus radii for a Mach-independent polar.

    The last query dimension is always the annulus. Leading dimensions may
    include blades or azimuths. Preserve clamping and confidence on every call.
    """
    def __init__(self, grid, span):
        radial, self.re, _, self.angle = grid.axes
        self.indices = np.arange(len(span))
        table = grid.values[:, :, 0]
        if len(radial) == 1:
            self.table = np.broadcast_to(table, (len(span), *table.shape[1:]))
            self.outside = False
        else:
            i, fraction, self.outside = _interval(radial, span)
            w = fraction[:, None, None, :]
            self.table = table[i]*(1-w) + table[i+1]*w

    def evaluate(self, reynolds, alpha_deg):
        j, a, clipped = _interval(self.angle, alpha_deg)
        clipped = clipped | self.outside
        r, table = self.indices, self.table
        if len(self.re) == 1:
            out = (1-a)*table[r, 0, j] + a*table[r, 0, j+1]
        else:
            i, w, outside = _interval(self.re, np.log(np.maximum(reynolds, 1e-20)))
            clipped = clipped | outside
            left = (1-a)*table[r, i, j] + a*table[r, i, j+1]
            right = (1-a)*table[r, i+1, j] + a*table[r, i+1, j+1]
            out = (1-w)*left + w*right
        q = out[..., 2] if out.shape[-1] == 3 else np.full(clipped.shape, -1.)
        return out[..., 0], out[..., 1], clipped, q


class Sections:
    def __init__(self, case):
        self.case = case
        self.grid = PolarGrid(case.polar_grid) if case.polar_grid else None
        self.polar = None if case.polar is None else np.asarray(case.polar).T
        self.camber = np.array(case.zero_lift_deg).T if case.zero_lift_deg else None

    def evaluate(self, span, chord, speed, alpha):
        if self.grid:
            return self.grid.evaluate(span, chord * speed / self.case.viscosity_m2_s,
                                      speed / self.case.speed_of_sound_m_s, np.rad2deg(alpha))
        if self.polar is None:
            if self.camber is not None:
                alpha = alpha - np.deg2rad(np.interp(span, *self.camber))
            cl = np.clip(2 * np.pi * alpha, -1.2, 1.2)
            cd = 0.012 + 0.018 * cl**2
            limited = np.abs(2 * np.pi * alpha) > 1.2
        else:
            angles, lift, drag = self.polar
            a_deg = np.rad2deg(alpha)
            cl = np.interp(a_deg, angles, lift)
            cd = np.interp(a_deg, angles, drag)
            limited = (a_deg < angles[0]) | (a_deg > angles[-1])
        return cl, cd, limited, np.full_like(cl, -1.)
