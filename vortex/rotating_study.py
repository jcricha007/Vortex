"""Mesh convergence and pose-matched deflection gauges for the rotating beam."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from .rotating import analyze,read_grip,reference,save

HEADER = ("pose","case_sha256","blade","rpm","collective_deg","radius_m","channel","reading","band","source")
CHANNELS = {"axial_mm":("axial_m",1000.),"tangent_mm":("tangent_m",1000.),"pitch_deg":("pitch_change_deg",1.)}


def value(stations,key,r):
    return float(np.interp(r,[s["radius_m"] for s in stations],[s[key] for s in stations]))


def change(a,b):
    """Interpolate coarse results only. Include all fine stations and grip rotations."""
    old,new = a["stations"],b["stations"]
    displacement = []
    pitch = []
    for s in new:
        r = s["radius_m"]
        displacement.append(np.linalg.norm([s[k]-value(old,k,r) for k in ("radial_m","tangent_m","axial_m")]))
        pitch.append(abs(s["pitch_change_deg"]-value(old,"pitch_change_deg",r)))
    peak = b["peak_over_span"]*(new[-1]["radius_m"]-new[0]["radius_m"])
    ratio = float(max(displacement)/max(peak,1.e-9))
    pull = abs(a["root_force_N"][0]-b["root_force_N"][0])/max(abs(b["root_force_N"][0]),1.e-9)
    rotation = 0.
    if "grip" in b:
        rotation = float(np.max(abs(np.subtract(a["grip"]["joint_rotations_deg"],b["grip"]["joint_rotations_deg"]))))
    return dict(displacement_fraction=ratio,pitch_delta_deg=max(pitch),pull_fraction=pull,
                joint_delta_deg=rotation,passed=bool(ratio<=.005 and max(pitch)<=.01 and pull<=.001 and rotation<=.01))


def template(ref):
    c = ref["case"]
    return [dict(zip(HEADER,(ref["pose"],ref["inputs_sha256"]["case.json"],1,c.rpm,c.collective_deg,
                              c.radius_m,k,"","",""))) for k in CHANNELS]


def gauges(ref,stations,path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader = csv.DictReader(f,strict=True)
        if tuple(reader.fieldnames or ())!=HEADER:
            raise ValueError("Use the generated gauge template")
        rows = list(reader)
    if not rows:
        raise ValueError("Supply gauge records")
    c = ref["case"]
    checked = []
    seen = set()
    for row in rows:
        if (None in row or None in row.values() or row["pose"]!=ref["pose"]
                or row["case_sha256"]!=ref["inputs_sha256"]["case.json"] or row["blade"]!="1"
                or float(row["rpm"])!=c.rpm or float(row["collective_deg"])!=c.collective_deg):
            raise ValueError("Gauge case, pose or operating condition mismatch")
        channel,r = row["channel"],float(row["radius_m"])
        reading,band = float(row["reading"]),float(row["band"])
        key = (channel,r,row["source"].strip())
        if (not np.isfinite([reading,band,r]).all() or band<0 or not key[-1] or key in seen
                or channel not in CHANNELS or not stations[0]["radius_m"]<=r<=stations[-1]["radius_m"]):
            raise ValueError("Check gauge source, radius, channel, reading, band and duplicate samples")
        seen.add(key)
        field,scale = CHANNELS[channel]
        predicted = scale*value(stations,field,r)
        checked.append(dict(row,predicted=predicted,error=predicted-reading,within_band=abs(predicted-reading)<=band))
    return checked


def study(ref,material,levels,grip=None,readings=None):
    if (not 3<=len(levels)<=6 or any(type(n)!=int or not 4<=n<=400 for n in levels)
            or sorted(set(levels))!=list(levels)):
        raise ValueError("Supply three to six increasing mesh divisions in 4..400")
    results,records = [],[]
    for n in levels:
        record = analyze(ref,material,n,grip=grip)
        row = record["rotating"]
        if results and row["elements"]<=results[-1]["elements"]:
            raise ValueError("Selected levels do not refine the structural mesh")
        results.append(row)
        delta = change(results[-2],row) if len(results)>1 else {}
        records.append(dict(divisions=n,elements=row["elements"],peak_over_span=row["peak_over_span"],
                            max_pitch_change_deg=row["max_pitch_change_deg"],radial_N=row["root_force_N"][0],
                            residual_Nm=row["history"][-1]["residual_Nm"],change=delta))
    measured = gauges(ref,row["stations"],readings) if readings else []
    ok = all(item["change"]["passed"] for item in records[-2:])
    return dict(schema="vortex.rotating-study/1",levels=records,mesh_status="settled" if ok else "review",
                finest=record,gauges=measured,measurement_status=("unmeasured" if not measured else
                "within supplied bands" if all(r["within_band"] for r in measured) else "outside supplied bands"),
                readings_sha256=hashlib.sha256(readings.read_bytes()).hexdigest() if readings else None,
                scope="Structural mesh only. Fixed aerodynamic grid. Gauge agreement is independent of refinement.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","material"):
        p.add_argument(name,type=Path)
    p.add_argument("--levels",nargs="+",type=int,default=[32,64,128,256])
    p.add_argument("--grip",type=Path)
    p.add_argument("--katana-root",type=Path)
    p.add_argument("--readings",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    try:
        ref = reference(a.run,a.katana)
        grip = read_grip(a.katana,ref,a.grip,a.katana_root)
        data = study(ref,json.loads(a.material.read_bytes()),a.levels,grip,a.readings)
        tables = dict(template=template(ref),stations=data["finest"]["rotating"]["stations"])
        if data["gauges"]:
            tables["comparisons"] = data["gauges"]
        save(a.out,data,tables)
        print(data["mesh_status"],data["measurement_status"])
    except (OSError,ImportError,KeyError,csv.Error,TypeError,ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
