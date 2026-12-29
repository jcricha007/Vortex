"""Read an APC PE0 station table and compare it to a measured blade."""
import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

from .airfoil import naca, outline
from .case import Case, number
from .output import csv_text

INCH = .0254


def _value(text,name):
    match = re.findall(r"^\s*"+name+r":\s+(\S+)",text,re.MULTILINE)
    if len(match)!=1:
        raise ValueError("Expected one APC "+name)
    return number(float(match[0]),name)


def parse(text, *, name="APC propeller", cells=12, root=None):
    """Only use geometric LE to TE twist. Quoted and gauge pitch are distinct."""
    if not isinstance(text,str) or len(text)>500000:
        raise ValueError("Use a PE0 geometry file under 500 kB")
    radius = _value(text,"RADIUS")
    blades = _value(text,"BLADES")
    hub = _value(text,"HUBRAD")
    transition = _value(text,"HUBTRA")
    if not 0 <= hub <= transition < radius or not blades.is_integer():
        raise ValueError("Check APC radii and blade count")
    cutout = max(.05,transition/radius) if root is None else number(root,"Active root")
    if cutout<hub/radius:
        raise ValueError("Do not place active sections inside the hub")
    lines = text.splitlines()
    start = next((i for i,s in enumerate(lines) if s.strip().startswith("STATION ")),None)
    if start is None or len(lines)<=start+2:
        raise ValueError("Missing APC station table")
    head = lines[start].split()
    units = lines[start+1].split()
    if (head[:9]!=["STATION","CHORD","PITCH","PITCH","PITCH","SWEEP(Y)","RAKE(Z)","THICKNESS","TWIST"]
            or units[:9]!=["(IN)","(IN)","(QUOTED)","(LE-TE)","(PRATHER)","(IN)","(IN)","RATIO","(DEG)"]):
        raise ValueError("Expected APC station dimensions in inches and twist in degrees")
    stations = []
    for line in lines[start+2:]:
        if not line.strip():
            break
        cols = line.split()
        if len(cols)!=len(head):
            raise ValueError("Incomplete APC station")
        r,chord,quoted,le_te,gauge,_,_,thickness,twist = [
            number(float(v),"Station value") for v in cols[:9]]
        if not 0<=r<=radius or (stations and r<=stations[-1]["r_in"]) or not 0<thickness<1:
            raise ValueError("Check station order, radius and thickness")
        angle = math.degrees(math.atan2(le_te,2*math.pi*r)) if r>0 else 0.
        if r>=cutout*radius and abs(angle-twist)>.1:
            raise ValueError("Inconsistent LE-TE pitch and twist")
        stations.append(dict(r_in=r,r_R=r/radius,chord_m=chord*INCH,twist_deg=twist,
                             le_te_pitch_in=le_te,quoted_pitch_in=quoted,prather_pitch_in=gauge,
                             thickness_ratio=thickness))
    if len(stations)<2 or stations[-1]["r_in"]!=radius or stations[0]["r_R"]>cutout:
        raise ValueError("APC table must cover the active blade through the tip")
    foils = []
    for match in re.finditer(r"^\s*AIRFOIL(\d+):\s*([\d.]+),\s*(\S+)",text,re.MULTILINE):
        pos = number(float(match[2]),"Airfoil transition")/radius
        if not 0<=pos<=1 or (foils and pos<foils[-1]["r_R"]):
            raise ValueError("Check airfoil transition radii")
        foils.append(dict(r_R=pos,profile=match[3]))
    digest = hashlib.sha256(text.encode()).hexdigest()
    source = ["APC PE0 | geometric LE-TE twist | SHA256 "+digest,
              "Hub transition at %.6g R. No sweep or rake in disk projection."%(transition/radius)]
    source += [f"APC section {p['profile']} at {p['r_R']:.6g} R" for p in foils]
    case = Case(schema="vortex.case/1",name=name,blade_count=int(blades),radius_m=radius*INCH,
                collective_deg=0.,rpm=1000.,axial_m_s=0.,density_kg_m3=1.225,viscosity_m2_s=1.5e-5,
                speed_of_sound_m_s=340.8,cells_per_radius=cells,root_cutout=cutout,
                sections=[(r["r_R"],r["chord_m"],r["twist_deg"]) for r in stations],
                source_notes=source,max_steps=6500,wake_enabled=False)
    return case,dict(stations=stations,airfoils=foils,sha256=digest,hub_R=hub/radius,
                     transition_R=transition/radius,active_root_R=cutout)


def profiles(case,record,e63):
    a = record["airfoils"]
    if [p["profile"].upper() for p in a]!=["E63","APC12"] or a[0]["r_R"]>=a[1]["r_R"]:
        raise ValueError("This camber option requires an E63 to APC12 transition")
    offsets = [(a[0]["r_R"],outline(e63)),(a[1]["r_R"],naca("4412"))]
    return replace(case,zero_lift_deg=offsets,source_notes=[
        *case.source_notes,"APC12 as NACA 4412. Thin-airfoil zero lift only.",
        "E63 input SHA256 "+hashlib.sha256(e63.encode()).hexdigest()])


def differences(case,reference):
    if (case.blade_count!=reference.blade_count or len(reference.stages())!=1
            or not math.isclose(case.radius_m,reference.radius_m,rel_tol=1e-5)):
        raise ValueError("Use matching rotor radius and blade count")
    span,chord,angle = np.array(case.sections).T
    rows = []
    for r,c,a in reference.sections:
        if r<max(case.root,reference.root):
            continue
        delta = float(np.interp(r,span,angle))-a
        rows.append(dict(r_R=r,reference_chord_mm=c*1000,reference_twist_deg=a,
                         delta_chord_mm=1000*(float(np.interp(r,span,chord))-c),
                         delta_twist_deg=delta,
                         delta_total_pitch_deg=delta+case.collective_deg-reference.collective_deg))
    if len(rows)<2:
        raise ValueError("Need at least two shared active stations")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file",type=Path)
    p.add_argument("--reference",type=Path,help="Compare with an existing Vortex case")
    p.add_argument("--e63",type=Path,help="Apply E63 and APC12 camber offsets")
    p.add_argument("--root",type=float,help="Override hub transition cutout in r/R")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        case,record = parse(args.file.read_bytes().decode("utf-8-sig"),name=args.file.stem,root=args.root)
        if args.e63:
            case = profiles(case,record,args.e63.read_bytes().decode("utf-8-sig"))
        if args.reference:
            ref = Case.read(args.reference)
            record["reference_sha256"] = hashlib.sha256(args.reference.read_bytes()).hexdigest()
            record["deltas"] = differences(case,ref)
        args.out.mkdir(parents=True)
        for name,data in (("case",case.data()),("apc",record)):
            (args.out/(name+".json")).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
        for key in ("stations","deltas"):
            if key in record:
                (args.out/(key+".csv")).write_text(csv_text(record[key]),encoding="utf8",newline="")
        print(len(record["stations"]),"stations.",record["airfoils"])
    except (OSError,ValueError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
