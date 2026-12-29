"""Fit independent, point-specific blade motion and disk inflow observations."""
import csv
import hashlib
import io
import math

import numpy as np

from .case import number
from .motion import settings


def _fit(samples, name,order=1):
    if len(samples)<2*order+2:
        raise ValueError(f"Supply at least {2*order+2} independent observations for {name}")
    matrix = np.array([[1.]+[r*f(k*t) for k in range(1,order+1)
                             for f in (math.cos,math.sin)] for t,r in samples])
    values = np.array(list(samples.values()))
    coeff,_,rank,s = np.linalg.lstsq(matrix,values,rcond=None)
    if rank<3 or s[0]/s[-1]>100:
        raise ValueError(f"Poor azimuth coverage for {name}")
    return dict(coefficients=coeff.tolist(),count=len(values),condition=float(s[0]/s[-1]),
                rms=float(np.sqrt(np.mean((matrix@coeff-values)**2))))


def samples(text,groups=None):
    columns = ["point","azimuth_deg","r_over_R","flap_deg","induced_m_s"]
    if not isinstance(text,str) or len(text)>500000:
        raise ValueError("Choose an observation CSV under 500 kB")
    try:
        rows = list(csv.reader(io.StringIO(text.lstrip("\ufeff")),strict=True))
    except csv.Error as exc:
        raise ValueError("Invalid motion CSV") from exc
    if not rows or rows[0]!=columns or not 2<=len(rows)<=8193:
        raise ValueError("Expected 1–8192 rows of "+",".join(columns))
    data = {point:({}, {}) for point in groups} if groups is not None else {}
    for line,row in enumerate(rows[1:],2):
        if len(row)!=5:
            raise ValueError(f"Check observation line {line}")
        label,deg,radius,flap,induced = map(str.strip,row)
        angle = number(float(deg),"Azimuth")
        if not label or (groups is not None and label not in data) or not 0<=angle<=360 or not (flap or induced):
            raise ValueError(f"Check flight point, azimuth and measurements on line {line}")
        theta = math.radians(angle%360)
        blade,disc = data.setdefault(label,({}, {}))
        if flap:
            if (theta,1.) in blade:
                raise ValueError("Repeated flap sample at the same azimuth")
            blade[theta,1.] = number(float(flap),"Flap")
        if induced:
            r = number(float(radius),"Radius fraction")
            key = (theta if r else 0.,r)
            if not 0<=r<=1 or key in disc:
                raise ValueError("Use unique inflow locations within the disk")
            disc[key] = number(float(induced),"Induced velocity")
    return data


def fit(text,groups,model):
    data = samples(text,groups)
    results = {}
    for label,(blade,disc) in data.items():
        channels = {row["quantity"] for row in groups[label]}
        point = dict(model)
        record = {}
        if not blade and not disc:
            raise ValueError("Missing measurements for "+label)
        if blade:
            if model["inertia_kg_m2"] is not None or model["flap_deg"] is not None or "flap_deg" in channels:
                raise ValueError("Use measured flap as an input or a comparison, never both")
            record["flap_deg"] = _fit(blade,"flap",model["harmonics"])
            point.update(flap_deg=record["flap_deg"]["coefficients"])
        if disc:
            if model["inflow"]!="uniform" or "tip_induced_m_s" in channels:
                raise ValueError("Disable other inflow models and inflow comparisons for fitted inflow")
            record["induced_m_s"] = _fit(disc,"inflow")
            mean,x,y = record["induced_m_s"]["coefficients"]
            if mean<=0:
                raise ValueError("The fitted mean induced velocity must be positive")
            point.update(inflow="fitted",gradient_xy=[x/mean,y/mean])
        record["model"] = settings(point)
        results[label] = record
    return dict(sha256=hashlib.sha256(text.encode()).hexdigest(),fits=results)
