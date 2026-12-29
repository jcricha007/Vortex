"""Build a compact workbench comparison from a verified steady Vortex run."""
import argparse
import csv
import json
from pathlib import Path

from .anvil import read_run
from .case import number


CHANNELS = ("r_over_R","chord_m","pitch_deg","axial_m_s","swirl_m_s","dT_dr_N_m","Re")


def build(run,solid=None):
    case,_,_,meta = read_run(run)
    doc = json.loads((run/"summary.json").read_bytes())
    data = dict(schema="vortex.review/1",name=case.name,radius_m=case.radius_m,
                rpm=case.rpm,blade_count=case.blade_count,collective_deg=case.collective_deg,
                axial_m_s=case.axial_m_s,summary=doc["summary"],warnings=doc["warnings"],
                inputs_sha256=meta["inputs_sha256"],stages=[])
    for i,s in enumerate(doc["stages"],1):
        with (run/("rings.csv" if i==1 else "rings-2.csv")).open(encoding="utf-8-sig",newline="") as f:
            rows = list(csv.DictReader(f))
        rings = {k:[number(float(row[k]),k) for row in rows] for k in CHANNELS}
        data["stages"].append(dict(rpm=s["rpm"],blade_count=s["blade_count"],rings=rings))
    if solid is not None:
        record = json.loads(solid.read_bytes())
        if (len(data["stages"])!=1 or record["schema"]!="vortex.solid-comparison/1"
                or record["inputs_sha256"]!=data["inputs_sha256"] or record["aero_rpm"]!=case.rpm):
            raise ValueError("The solid must use this exact single-rotor steady solution")
        data["solid"] = record
    return data


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("--solid",type=Path,help="matching comparison.json")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    try:
        text = json.dumps(build(args.run,args.solid),allow_nan=False,indent=2)
        with args.out.open("x",encoding="utf8") as f:
            f.write(text+"\n")
    except (ValueError,KeyError,TypeError,ArithmeticError,OSError,csv.Error) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
