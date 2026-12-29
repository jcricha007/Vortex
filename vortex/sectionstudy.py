"""Build and check station-specific polar requests from one KATANA pose and steady runs."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from .airfoil import profiles, _result
from .anvil import read_run, verify_export
from .experimental import measured
from .output import csv_text
from .polars import PolarGrid


COLUMNS = ["station","profile_sha256","reynolds","alpha_deg","cl","cd"]


def stations(katana,first,receipt):
    """Link unposed profile identities to the checked radial projection."""
    sections = profiles(katana/"cad")
    if len(sections)!=len(first.sections):
        raise ValueError("KATANA profile count differs from the blade stations")
    offset = receipt["root_offset_mm"]*.001/first.radius_m
    for index,s in enumerate(sections):
        s.update(index=index,span=s["radius"],radius=offset+(1-offset)*s["radius"])
        s["chord_mm"] = first.sections[index][1]*1000
    axis = np.array([s["radius"] for s in sections])
    if np.any(np.diff(axis)<=0) or not np.allclose(
            axis,np.asarray(first.sections)[:,0],atol=1e-10,rtol=0):
        raise ValueError("Section radii must match the projected KATANA geometry")
    return sections


def plan(katana,runs):
    """Use the operating envelope of the solver queries, including all active strips."""
    if not 1<=len(runs)<=32:
        raise ValueError("Use one to 32 steady runs")
    samples, conditions = [], []
    for i,folder in enumerate(runs):
        case,_,_,meta = read_run(folder)
        if len(case.stages())!=1:
            raise ValueError("Use an isolated KATANA rotor")
        receipt = verify_export(katana,case)
        if i==0:
            first = case
        conditions.append(dict(index=i,rpm=case.rpm,axial_m_s=case.axial_m_s,
                               inputs_sha256=meta["inputs_sha256"]))
        with (folder/"rings.csv").open(encoding="utf-8-sig",newline="") as f:
            for r in csv.DictReader(f):
                row = {k:float(r[k]) for k in ("r_over_R","Re","alpha_deg","mach","dT_N","dQ_Nm")}
                if not all(map(math.isfinite,row.values())) or row["Re"]<1:
                    raise ValueError("Invalid operating sample")
                samples.append(dict(run=i,**row))
    sections = stations(katana,first,receipt)
    axis = np.array([s["radius"] for s in sections])
    weights = np.zeros((len(samples),len(axis)))
    for i,row in enumerate(samples):
        x = row["r_over_R"]
        if not axis[0]<=x<=axis[-1]:
            raise ValueError("Strip outside KATANA stations")
        j = min(max(1,int(np.searchsorted(axis,x))),len(axis)-1)
        w = (x-axis[j-1])/(axis[j]-axis[j-1])
        weights[i,j-1:j+1] = (1-w,w)
    for name in ("dT_N","dQ_Nm"):
        load = np.abs([r[name] for r in samples])
        shares = load@weights/load.sum() if load.sum() else [None]*len(axis)
        for section,share in zip(sections,shares):
            section["thrust_share" if name=="dT_N" else "torque_share"] = None if share is None else float(share)
    for j,section in enumerate(sections):
        used = [r for r,w in zip(samples,weights[:,j]) if w>0]
        section["queries"] = len(used)
        section["local_Re"] = _bounds(used,"Re") if used else None
    re_lo,re_hi = _bounds(samples,"Re")
    lo,hi = _bounds(samples,"alpha_deg")
    levels = sorted(set(int(round(x)) for x in np.geomspace(max(1,math.floor(.9*re_lo)),
                                                            max(2,math.ceil(1.1*re_hi)),6)))
    angles = list(range(math.floor(lo)-1,math.ceil(hi)+2))
    if len(angles)*len(sections)*len(levels)>32768:
        raise ValueError("Polar request exceeds 32768 rows. Split the operating study.")
    req = dict(schema="vortex.section-study/1",geometry_hash=receipt["geometry_hash"],
               pose_hash=receipt["cad_pose_hash"],conditions=conditions,sections=sections,
               observed_Re=[re_lo,re_hi],observed_alpha_deg=[lo,hi],observed_mach=_bounds(samples,"mach"),
               requested_Re=levels,requested_alpha_deg=angles,
               scope="Projected profiles. Load shares distribute absolute strip loads by span interpolation.")
    return first,req


def _bounds(rows,key):
    values = [r[key] for r in rows]
    return [min(values),max(values)]


def coordinates(katana,section):
    """Export a normalized, unposed station without changing its thickness or trailing edge."""
    raw = (katana/"cad"/"profiles-xy"/f"{section['index']:03d}.csv").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=section["sha256"]:
        raise ValueError("Changed section coordinates")
    points = np.loadtxt(io.BytesIO(raw),delimiter=",",skiprows=1)
    if points.ndim!=2 or points.shape[1]!=3 or not np.isfinite(points).all():
        raise ValueError("Invalid KATANA station coordinates")
    xy = points[:,:2].copy()
    xy -= xy[np.argmin(xy[:,0])].copy()
    if not math.isclose(float(xy[:,0].max()),section["chord_mm"],rel_tol=1e-6):
        raise ValueError("Profile chord and station differ")
    xy /= section["chord_mm"]
    return f"KATANA station {section['index']} r/R {section['radius']:.9g}\n"+"".join(
        f"{x:.16g} {y:.16g}\n" for x,y in xy)


def template(request):
    return csv_text([dict(station=s["index"],profile_sha256=s["sha256"],reynolds=reynolds,
                          alpha_deg=a,cl="",cd="") for s in request["sections"]
                     for reynolds in request["requested_Re"] for a in request["requested_alpha_deg"]])


def compile_grid(request,text,kind,source,law="log"):
    if law != "log" and kind != "measured":
        raise ValueError("Use inverse-sqrt only with measured station sweeps")
    if kind not in ("measured","computed") or not isinstance(source,str) or not 1<=len(source.strip())<=120:
        raise ValueError("Identify measured or computed data and supply a source of 1–120 characters")
    if len(text)>8_000_000:
        raise ValueError("Station data exceed 8 MB")
    reader = csv.reader(io.StringIO(text.lstrip("\ufeff")),strict=True)
    if next(reader,[])!=COLUMNS:
        raise ValueError("Expected "+",".join(COLUMNS))
    stations = request["sections"]
    groups = [[] for _ in stations]
    for row in reader:
        if len(row)!=6 or not row[0].isdigit():
            raise ValueError("Expected six fields with a station index")
        j = int(row[0])
        if j>=len(stations) or row[1]!=stations[j]["sha256"]:
            raise ValueError("Profile fingerprint or station differs from this KATANA export")
        if not all(x.strip() for x in row[2:]):
            raise ValueError("Incomplete station polar")
        groups[j].append(list(map(float,row[2:])))
    sweeps = []
    for s,group in zip(stations,groups):
        if not group:
            raise ValueError(f"Missing profile at station {s['index']}")
        buf = io.StringIO()
        csv.writer(buf).writerows([COLUMNS[2:],*group])
        curves = measured(buf.getvalue(),source,law)
        sweeps.append(curves)
    re_lo = max(p["reynolds"][0] for p in sweeps)
    re_hi = min(p["reynolds"][-1] for p in sweeps)
    a_lo = max(p["common_alpha_deg"][0] for p in sweeps)
    a_hi = min(p["common_alpha_deg"][1] for p in sweeps)
    for name,lo,hi in (("Re",re_lo,re_hi),("alpha_deg",a_lo,a_hi)):
        low,high = request["observed_"+name]
        if lo>=hi or lo>low or hi<high:
            raise ValueError(f"Common {name} range {lo:g} to {hi:g} does not cover {low:g} to {high:g}")
    levels = sorted({x for p in sweeps for x in p["reynolds"] if re_lo<=x<=re_hi})
    angles = sorted({row[3] for p in sweeps for row in p["grid"]["rows"] if a_lo<=row[3]<=a_hi})
    if len(levels)*len(angles)*len(stations)>32768:
        raise ValueError("Station grid exceeds 32768 rows")
    re_values,a_values = np.meshgrid(levels,angles,indexing="ij")
    rows = []
    for s,polar in zip(stations,sweeps):
        cl,cd,limited,_ = PolarGrid(polar["grid"]).evaluate(0.,re_values,0.,a_values)
        if np.any(limited):
            raise ValueError("Extrapolation required")
        rows.extend((s["radius"],float(re),0.,float(a),float(l),float(d))
                    for re,a,l,d in zip(re_values.flat,a_values.flat,cl.flat,cd.flat))
    digest = hashlib.sha256(text.encode()).hexdigest()
    label = f"{kind.title()} | {source} | geometry {request['geometry_hash']} | input {digest}"
    if law != "log":
        label += " | inverse-sqrt Re"
    return _result(rows,label,stations,data_kind=kind,source=source,input_sha256=digest,
                   interpolation=law,reynolds=levels,station_test_levels=[p["measured_reynolds"] for p in sweeps],
                   station_log_holdouts=[p["log_holdouts"] for p in sweeps],
                   station_holdouts=[p["holdouts"] for p in sweeps],
                   scope="Common Reynolds and incidence overlap. Constant across Mach.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("katana",type=Path)
    p.add_argument("runs",type=Path,nargs="+")
    p.add_argument("--data",type=Path)
    p.add_argument("--kind",choices=["computed","measured"])
    p.add_argument("--source")
    p.add_argument("--re-law",choices=("log","inverse-sqrt"),default="log")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        case,request = plan(args.katana,args.runs)
        result = None
        if args.data:
            result = compile_grid(request,args.data.read_bytes().decode("utf-8-sig"),args.kind,args.source,args.re_law)
            notes = [n for n in case.source_notes if not n.startswith("Generic section model.")]
            case = replace(case,polar=None,zero_lift_deg=None,polar_grid=result["grid"],
                           source_notes=notes+["Station polar input "+result["input_sha256"]])
        elif args.kind or args.source or args.re_law!="log":
            raise ValueError("Supply --data with its kind and source")
        shapes = [coordinates(args.katana,s) for s in request["sections"]]
        args.out.mkdir(parents=True)
        for s,shape in zip(request["sections"],shapes):
            name = f"section-{s['index']:03d}.dat"
            s.update(normalized_file=name,normalized_sha256=hashlib.sha256(shape.encode()).hexdigest())
            (args.out/name).write_bytes(shape.encode())
        (args.out/"request.json").write_text(json.dumps(request,indent=2,allow_nan=False)+"\n",encoding="utf8")
        (args.out/"template.csv").write_text(template(request),encoding="utf8",newline="")
        from .sectiontest import balance_template
        (args.out/"balance-template.csv").write_text(balance_template(request),encoding="utf8",newline="")
        print("Requested Reynolds levels",request["requested_Re"])
        if result:
            (args.out/"grid.csv").write_text(result.pop("csv"),encoding="utf8",newline="")
            for name,obj in (("polar",result),("case",case.data())):
                (args.out/(name+".json")).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf8")
            print("Built",len(result["grid"]["rows"]),"rows for the first case")
    except (ValueError,KeyError,IndexError,csv.Error,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
