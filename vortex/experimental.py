"""Resample single-profile wind tunnel sweeps without extrapolating measured data."""
import csv
import hashlib
import io
import math
import numpy as np

from .airfoil import _result


def _lsat(text):
    """Read the mean alpha, Cl and Cd columns of UIUC LSAT drag files."""
    lines = iter(s.strip() for s in text.splitlines() if s.strip())

    def take(prefix):
        line = next(lines, "")
        if not line.lower().startswith(prefix.lower()):
            raise ValueError(f"Missing LSAT field {prefix}")
        return line[len(prefix):].strip()

    name, builder, condition = take("Airfoil:"), take("Builder:"), take("Comment:")
    take("Number of Reynolds #'s:")
    levels = int(take(""))
    if not 2 <= levels <= 64 or not name:
        raise ValueError("Supply one labeled airfoil with 2 to 64 Reynolds sweeps")
    rows = []
    for _ in range(levels):
        take("Average Reynolds #:")
        re = float(take(""))
        take("Number of angles of attack:")
        count = int(take(""))
        header = take("").lower().replace(" ", "").split("/")
        if header[:3] != ["alpha","cl","cd"] or not 2 <= count <= 4096:
            raise ValueError("Expected LSAT drag results with alpha, Cl and Cd")
        if any(row[0] == re for row in rows):
            raise ValueError("Duplicate Reynolds sweep")
        for _ in range(count):
            point = take("").split()
            if len(point) < 3:
                raise ValueError("Missing LSAT coefficient")
            rows.append((re,*map(float, point[:3])))
        take("Tabulated from")
    if any(not x.lower().startswith("file ") for x in lines):
        raise ValueError("Unexpected trailing data in LSAT file")
    return f"UIUC LSAT {name} {condition} {builder}", rows


def _csv(text, name):
    reader = csv.reader(io.StringIO(text), strict=True)
    if next(reader, []) != ["reynolds","alpha_deg","cl","cd"]:
        raise ValueError("Use reynolds,alpha_deg,cl,cd or a UIUC LSAT drag file")
    try:
        return name, [tuple(map(float,row)) for row in reader]
    except csv.Error as exc:
        raise ValueError("Invalid measured CSV") from exc


def _holdouts(curves, lo, hi):
    # Evaluate only at real withheld sample angles. Use adjacent sweeps as provided.
    checks = []
    for (a,left),(level,mid),(b,right) in zip(curves,curves[1:],curves[2:]):
        points = mid[(mid[:,0]>=lo) & (mid[:,0]<=hi)]
        w = math.log(level/a)/math.log(b/a)
        row = dict(reynolds=level, samples=len(points), lower=a, upper=b)
        for j,key in [(1,"cl"),(2,"cd")]:
            y0 = np.interp(points[:,0],left[:,0],left[:,j])
            y1 = np.interp(points[:,0],right[:,0],right[:,j])
            error = (1-w)*y0 + w*y1 - points[:,j]
            row[key+"_mae"] = float(np.mean(abs(error))) if len(points) else None
            row[key+"_max_error"] = float(max(abs(error))) if len(points) else None
        checks.append(row)
    return checks


def measured(text, name):
    if not isinstance(text,str) or len(text)>2_000_000 or not isinstance(name,str) or not name.strip():
        raise ValueError("Supply a named single-airfoil polar up to 2 MB")
    digest = hashlib.sha256(text.encode()).hexdigest()
    text = text.lstrip("\ufeff").strip()
    label, rows = _lsat(text) if text.lower().startswith("airfoil:") else _csv(text,name)
    data = {}
    for row in rows:
        if len(row)!=4 or not all(map(math.isfinite,row)):
            raise ValueError("Expected four finite measurements")
        re, alpha, cl, cd = row
        if not (1<=re<=1e9 and -180<=alpha<=180 and abs(cl)<=10 and 0<=cd<=10):
            raise ValueError("Invalid measured Reynolds number, angle or coefficient")
        data.setdefault(re,[]).append((alpha,cl,cd))
    if not 2 <= len(data) <= 64:
        raise ValueError("Supply 2 to 64 Reynolds levels")
    curves = [(re,np.array(sorted(data[re]))) for re in sorted(data)]
    if any(len(p)<2 or np.any(np.diff(p[:,0])<=0) for _,p in curves):
        raise ValueError("Each sweep needs at least two unique angles, with no duplicates")
    lo = max(p[0,0] for _,p in curves)
    hi = min(p[-1,0] for _,p in curves)
    if hi<=lo:
        raise ValueError("No common angle interval across the sweeps")
    # The union retains every original breakpoint inside the shared interval.
    angles = sorted({alpha for _,alpha,_,_ in rows if lo<=alpha<=hi})
    if len(angles)*len(curves)>32768:
        raise ValueError("Too many distinct angles for this many sweeps")
    grid, ranges = [], []
    for re,p in curves:
        x,cl,cd=p.T
        grid.extend((0.,re,0.,a,float(l),float(d))
                    for a,l,d in zip(angles,np.interp(angles,x,cl),np.interp(angles,x,cd)))
        ranges.append(dict(reynolds=re,alpha_deg=[float(x[0]),float(x[-1])],
                           points=len(x),largest_gap_deg=float(np.diff(x).max())))
    return _result(grid, f"Measured | {label} | input SHA256 {digest}",
                   [dict(radius=0,sha256=digest)], reynolds=sorted(data),
                   common_alpha_deg=[float(lo),float(hi)], sweeps=ranges,
                   holdouts=_holdouts(curves,lo,hi), input_points=len(rows),
                   scope="One airfoil. Linear alpha, log Re. Constant across Mach and span.")
