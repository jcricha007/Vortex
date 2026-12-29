"""Turn low-confidence hover-map queries into a focused KATANA tunnel request."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .anvil import read_run,verify_export
from .output import csv_text
from .sectionstudy import coordinates,stations,template
from .sectiontest import balance_template


def targets(sections,flags):
    if not flags:
        raise ValueError("No covered low-confidence queries in these points")
    span = [s["radius"] for s in sections]
    selected = set()
    for f in flags:
        r = f["r_R"]
        if not span[0]<=r<=span[-1]:
            raise ValueError("Strip outside the source stations")
        k = int(np.searchsorted(span,r))
        selected.add(k)
        if span[k]!=r:
            selected.add(k-1)
    # Outward spacing in Re, plus half a degree on each side of incidence.
    low = max(1,5000*math.floor(min(f["Re"] for f in flags)/5000))
    high = 5000*math.ceil(max(f["Re"] for f in flags)/5000)
    start = math.floor(min(f["alpha_deg"] for f in flags)*2)-1
    stop = math.ceil(max(f["alpha_deg"] for f in flags)*2)+1
    if len(selected)*(1+(high-low)//5000)*(stop-start+1)>32768:
        raise ValueError("Split the measurement request into smaller groups")
    levels = sorted({*range(low,high,5000),high})
    return [sections[k] for k in sorted(selected)],levels,[x/2 for x in range(start,stop+1)]


def request(folder,runs,output):
    flags = []
    for i,run in enumerate(runs):
        case,_,_,_ = read_run(run)
        receipt = verify_export(folder,case)
        if len(case.stages())!=1 or case.axial_m_s!=0:
            raise ValueError("Use isolated hover points from one pose")
        if i==0:
            profiles = stations(folder,case,receipt)
        with (run/"queries.csv").open(encoding="utf8") as f,(run/"rings.csv").open(encoding="utf8") as g:
            for q,r in zip(csv.DictReader(f),csv.DictReader(g),strict=True):
                if (q["covered"]!="True" or r["polar_limited"]!="False"
                        or any(float(q[k])!=float(r["r_over_R" if k=="r_R" else k])
                               for k in ("r_R","Re","alpha_deg","dT_N","dQ_Nm"))):
                    raise ValueError("Require matched, unclipped section queries")
                a,b = float(q["confidence_fine"]),float(q["confidence_direct"])
                if (not 0<=a<=1 or not 0<=b<=1 or
                        not math.isclose(a,float(r["polar_confidence"]),rel_tol=0,abs_tol=1e-12)):
                    raise ValueError("Invalid section confidence")
                if min(a,b)<.8:
                    flags.append(dict(rpm=case.rpm,cells=case.cells_per_radius,tip=case.tip_subdivisions,
                                      r_R=float(q["r_R"]),Re=float(q["Re"]),alpha_deg=float(q["alpha_deg"]),
                                      interpolated=a,direct=b))
    if not runs:
        raise ValueError("Supply at least one solved point")
    selected,re,alpha = targets(profiles,flags)
    req = dict(schema="vortex.section-study/1",geometry_hash=receipt["geometry_hash"],
               pose_hash=receipt["cad_pose_hash"],sections=selected,requested_Re=re,requested_alpha_deg=alpha,
               scope="Focused coupon request only. No measurements. Incomplete span and operating envelope.")
    output.mkdir(parents=True)
    for s in selected:
        text = coordinates(folder,s)
        s["normalized_sha256"] = hashlib.sha256(text.encode()).hexdigest()
        (output/f'profile-{s["index"]:03d}.dat').write_bytes(text.encode())
    for name,text in (("flags.csv",csv_text(flags)),("balance-template.csv",balance_template(req)),
                      ("coefficients.csv",template(req)),("request.json",json.dumps(req,allow_nan=False,indent=2))):
        (output/name).write_text(text,encoding="utf8",newline="")
    return req


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("katana",type=Path)
    p.add_argument("runs",type=Path,nargs="+")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        r = request(args.katana,args.runs,args.out)
        print(len(r["sections"]),"profiles",len(r["requested_Re"]),"Reynolds levels",
              len(r["requested_alpha_deg"]),"angles")
    except (OSError,KeyError,ValueError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
