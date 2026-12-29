"""Static bending, grip rotation and torsion checks on a verified KATANA blade."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from .anvil import verify_export
from .beam import solve
from .case import Case, number
from .elastic import torsional_flexibility, validate
from .layup import section
from .measure import statistics_for
from .output import csv_text
from .structure import grip
from .surface import assembly, rotate

HEADER = ("test", "pose_sha256", "load_radius_m", "gauge_radius_m", "channel",
          "load", "measured", "band")
CHANNELS = ("flap_mm", "edge_mm", "grip_flap_deg", "grip_edge_deg", "twist_deg")


def flexibility_weights(load_m, gauge_m, breaks):
    """Virtual work coefficients for constant EI zones measured from a rigid clamp."""
    if not isinstance(breaks,(list,tuple)) or len(breaks)>16:
        raise ValueError("Supply up to 16 internal break positions")
    a,b = number(load_m,"load position"),number(gauge_m,"gauge position")
    cuts = [0.,*(number(v,"zone boundary") for v in breaks)]
    if min(a,b)<=0 or any(x>=y for x,y in zip(cuts,cuts[1:])):
        raise ValueError("Use positive load and gauge distances and increasing breaks")
    x = np.minimum([*cuts,min(a,b)], min(a,b))
    # Integral of (a-x)(b-x) over the loaded part of each zone.
    return np.diff(a*b*x - .5*(a+b)*x*x + x**3/3)


def identify_flexure(samples, breaks):
    """Fit positive scalar EI from (load m, gauge m, N, displacement m)."""
    if not samples:
        raise ValueError("Supply independent calibration readings")
    matrix = np.array([flexibility_weights(a,b,breaks)*number(f,"force") for a,b,f,_ in samples])
    values = np.array([number(d,"deflection") for *_,d in samples])
    inv,_,rank,s = np.linalg.lstsq(matrix,values,rcond=None)
    if rank!=matrix.shape[1] or s[-1]<1e-8*s[0] or not np.all(np.isfinite(inv)) or min(inv)<=0:
        raise ValueError("Insufficient independent measurements or nonpositive rigidity")
    return dict(breaks_m=list(breaks), EI_Nm2=(1/inv).tolist(), condition=float(s[0]/s[-1]),
                calibration_residual_m=(matrix@inv-values).tolist())


def fixture(folder, spec):
    case = Case.read(folder/"case.json")
    if len(case.stages())!=1:
        raise ValueError("Choose one blade assembly")
    receipt = verify_export(folder,case)
    if not isinstance(spec,dict) or set(spec)-{
            "clamp_m","core_E_pa","core_density_kg_m3","shells","grip_Nm_rad","elastic","label"}:
        raise ValueError("Check test material and support fields")
    if not isinstance(spec.get("label"),str) or not spec["label"].strip():
        raise ValueError("Identify the material revision or illustrative assumptions")
    e, rho, root = (number(spec.get(k), k) for k in ("core_E_pa","core_density_kg_m3","clamp_m"))
    if min(e,rho)<=0 or not case.sections[0][0]*case.radius_m<=root<case.radius_m:
        raise ValueError("Check the modulus, density and clamp location")
    section(e,rho,spec.get("shells"))
    grip(spec.get("grip_Nm_rad"))
    if "elastic" in spec:
        validate(spec["elastic"])
    rings = rotate(assembly(case,folder/"cad")[0],-math.radians(case.phase_deg))
    span = rings[:,:,0].mean(axis=1)
    if (np.ptp(rings[:,:,0],axis=1).max()>1e-7 or abs(span[-1]-case.radius_m)>1e-7
            or np.any(np.diff(span)<=0) or root<span[0]-1e-10):
        raise ValueError("Use radial planes with a matching straight blade span")
    span[-1] = case.radius_m
    return case,receipt,span,rings[:,:,1:]


def template(case, receipt, spec):
    root = spec["clamp_m"]
    result = []
    for i,channel in enumerate(CHANNELS,1):
        if channel=="twist_deg" and "elastic" not in spec:
            continue
        gauge = root if channel.startswith("grip_") else case.radius_m
        result.append(dict(zip(HEADER, (f"test-{i}",receipt["cad_pose_hash"],case.radius_m,
                                        gauge,channel,"","",""),strict=True)))
    return csv_text(result)


def readings(text, case, pose, spec):
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")), strict=True)
    if tuple(reader.fieldnames or ())!=HEADER:
        raise ValueError("Expected "+",".join(HEADER))
    records = {}
    root = spec["clamp_m"]
    for row in reader:
        tag = row["test"].strip()
        if (None in row or None in row.values() or not tag or tag in records or len(tag)>80
                or row["channel"] not in CHANNELS or len(records)>=250):
            raise ValueError("Supply 1–250 unique tests with a channel and complete columns")
        if row["pose_sha256"]!=pose:
            raise ValueError("Specimen pose differs from this KATANA blade")
        for k in ("load_radius_m","gauge_radius_m","load","measured","band"):
            row[k] = None if k in ("measured","band") and not row[k].strip() else number(float(row[k]),k)
        x, sensor = row["load_radius_m"], row["gauge_radius_m"]
        if (not root<x<=case.radius_m or not root<=sensor<=case.radius_m or row["load"]==0
                or (row["channel"].startswith("grip_") and sensor!=root)
                or (row["channel"]=="twist_deg" and "elastic" not in spec)):
            raise ValueError("Check load and gauge radii, grip location, nonzero load and torsion input")
        if row["band"] is not None and (row["measured"] is None or row["band"]<0):
            raise ValueError("An absolute band needs a measurement and must be nonnegative")
        records[tag] = row
    if not records:
        raise ValueError("No readings supplied")
    return records.values()


def response(fixture_data, spec, row, divisions):
    case,_,span,profiles = fixture_data
    root,channel = spec["clamp_m"],row["channel"]
    x,sensor,load = (row[k] for k in ("load_radius_m","gauge_radius_m","load"))
    if channel=="twist_deg":
        cfg = spec["elastic"]
        flex = torsional_flexibility(case,cfg,np.array([min(sensor,x),x]),root)
        tip = math.degrees(load*flex[1])
        warnings = ["Twist exceeds specified limit"] if abs(tip)>cfg["max_twist_deg"] else []
        return math.degrees(load*flex[0]), warnings
    flap = "flap" in channel
    # A zero force puts a node at the exact displacement gauge.
    loads = [[x,0.,load] if flap else [x,load,0.], [sensor,0.,0.]]
    result = solve(span,profiles,root,loads,spec["core_E_pa"],spec["core_density_kg_m3"],
                   0.,divisions,shells=spec.get("shells"),grip_stiffness=spec.get("grip_Nm_rad"))
    gauge = min(result["stations"],key=lambda r:abs(r["radius_m"]-sensor))
    axis = "axial" if flap else "tangent"
    value = (math.degrees(gauge[axis+"_slope"]) if channel.startswith("grip_")
             else 1000*gauge[axis+"_m"])
    return value, result["warnings"]


def compare(folder, spec, text, source, divisions=32):
    data = fixture(folder,spec)
    case, receipt = data[:2]
    if not isinstance(source,str) or not source.strip() or not 2<=divisions<=160:
        raise ValueError("Identify the source and use 2–160 divisions")
    tests = readings(text,case,receipt["cad_pose_hash"],spec)
    rows = []
    for row in tests:
        value,warnings = response(data,spec,row,divisions)
        measured,band = row["measured"],row["band"]
        if measured is not None:
            if row["channel"]=="twist_deg":
                if abs(measured)>spec["elastic"]["max_twist_deg"]:
                    warnings.append("Measured twist exceeds specified limit")
            elif row["channel"].endswith("_mm"):
                if abs(measured)>50*(case.radius_m-spec["clamp_m"]):
                    warnings.append("Measured displacement exceeds 5% of free span")
            elif abs(math.radians(measured))>.1:
                warnings.append("Measured grip rotation exceeds 0.1 radians")
        error = value-measured if measured is not None else None
        status = "review" if warnings else "compared" if measured is not None else "prediction"
        gj = None
        if row["channel"]=="twist_deg" and measured and value*measured>0 and status=="compared":
            gj = spec["elastic"]["reference_GJ_Nm2"]*value/measured
        rows.append(dict(**row,predicted=value,error=error,status=status,quantity=row["channel"],
                         within_band=abs(error)<=band if band is not None and status=="compared" else None,
                         inferred_reference_GJ_Nm2=gj,warnings=" | ".join(warnings)))
    return dict(schema="vortex.static-test/1", source=source, katana=receipt, material=spec,
                readings_sha256=hashlib.sha256(text.encode()).hexdigest(), divisions=divisions,
                rows=rows,statistics=statistics_for(rows,CHANNELS),
                scope="Static incremental loads. Straight linear beam, independent pure torsion. "
                      "Inferred rigidity uses the reading and cannot validate that same reading.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("katana",type=Path)
    p.add_argument("material",type=Path)
    p.add_argument("--readings",type=Path)
    p.add_argument("--source")
    p.add_argument("--divisions",type=int,default=32)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose a new folder")
        spec = json.loads(args.material.read_bytes())
        if not args.readings:
            case,receipt,*_ = fixture(args.katana,spec)
            args.out.mkdir(parents=True)
            (args.out/"template.csv").write_text(template(case,receipt,spec),encoding="utf8",newline="")
            return
        raw = args.readings.read_bytes()
        report = compare(args.katana,spec,raw.decode("utf8"),args.source,args.divisions)
        args.out.mkdir(parents=True)
        (args.out/"readings.csv").write_bytes(raw)
        (args.out/"test.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
        (args.out/"response.csv").write_text(csv_text(report["rows"]),encoding="utf8",newline="")
        print(json.dumps(report["statistics"]))
    except (OSError,ValueError,TypeError,KeyError,IndexError,ArithmeticError,csv.Error) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
