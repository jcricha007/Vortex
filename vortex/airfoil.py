"""Build screening polars from four-digit NACA camber lines or airfoil outlines."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re

import numpy as np

from .case import number
from .polars import HEADER, PolarGrid


def zero_lift(x, camber):
    """Exact thin-airfoil integral for a piecewise linear mean camber line."""
    x, camber = np.asarray(x, float), np.asarray(camber, float)
    if (len(x)<3 or x[0]!=0 or x[-1]!=1 or np.any(np.diff(x)<=0)
            or not np.isfinite(x).all() or not np.isfinite(camber).all()):
        raise ValueError("Use increasing finite camber coordinates over the full chord")
    theta = np.arccos(1-2*x)
    slope = np.diff(camber)/np.diff(x)
    return math.degrees(float(slope @ np.diff(theta-np.sin(theta)))/np.pi)


def naca(code):
    if not isinstance(code,str) or not re.fullmatch(r"[0-9]{4}",code) or int(code[2:])==0:
        raise ValueError("Enter a four-digit NACA code with nonzero thickness")
    m, p = int(code[0])/100, int(code[1])/10
    if bool(m)!=bool(p):
        raise ValueError("Check maximum camber and its position")
    if not m:
        return 0.
    x = (1-np.cos(np.linspace(0,np.pi,2049)))/2
    z = np.where(x<p,m*(2*p*x-x*x)/p**2,m*(1-2*p+2*p*x-x*x)/(1-p)**2)
    return zero_lift(x,z)


def outline(text):
    """Unposed XY profile in Selig order, or KATANA profiles-xy CSV."""
    if not isinstance(text,str) or len(text)>500000:
        raise ValueError("Supply an airfoil file under 500 kB")
    lines = [s.strip() for s in text.lstrip("\ufeff").splitlines() if s.strip()]
    if not lines:
        raise ValueError("Empty airfoil profile")
    katana = lines[0]=="x_mm,y_mm,z_mm"
    if katana:
        lines = lines[1:]
    else:
        try:
            float(lines[0].split()[0])
        except ValueError:
            lines = lines[1:]
    points=[]
    for line in lines:
        v = list(map(float,line.split(",") if katana else line.split()))
        if len(v)!=(3 if katana else 2) or (katana and v[2]!=0) or not all(math.isfinite(q) for q in v):
            raise ValueError("Use two-column Selig coordinates or a flat KATANA XY profile")
        points.append(v[:2])
    if not 7 <= len(points) <= 8193:
        raise ValueError("Use 7 to 8193 ordered airfoil points")
    x,z = np.array(points).T
    le = int(np.argmin(x))
    chord = (x[0]+x[-1])/2-x[le]
    if not 1e-9 < chord < 1e6 or min(le,len(x)-le-1)<3 or abs(x[0]-x[-1])>.002*chord:
        raise ValueError("Start and end at the trailing edge with one shared leading edge")
    x=(x-x[le])/chord
    z=(z-z[le])/chord
    x[0]=x[-1]=1
    upper,lower=x[le::-1],x[le:]
    if np.any(np.diff(upper)<=0) or np.any(np.diff(lower)<=0):
        raise ValueError("Profile surfaces must be single-valued and ordered along the chord")
    grid=np.union1d(upper,lower)
    top=np.interp(grid,upper,z[le::-1])
    bottom=np.interp(grid,lower,z[le:])
    if np.min(top-bottom)<-1e-6 or not .001<=np.max(top-bottom)<=.5:
        raise ValueError("Check profile thickness, crossings and upper surface first")
    mean=(top+bottom)/2
    return zero_lift(grid,mean-grid*mean[-1])


def profiles(directory):
    """Read only the checked unposed XY profiles from a local CAD handoff."""
    root = Path(directory)
    doc = json.loads((root/"manifest.json").read_bytes())
    if (doc.get("type"),doc.get("schema_version"),doc.get("units")) != ("katana.cad-handoff",1,"mm"):
        raise ValueError("Expected KATANA v1 CAD handoff in mm")
    sections = doc["sections"]
    if not 2<=len(sections)<=2048:
        raise ValueError("Invalid number of KATANA profiles")
    output = []
    for i,section in enumerate(sections):
        name = f"profiles-xy/{i:03d}.csv"
        path = root/name
        if section["profile_file"]!=name or path.stat().st_size>500000:
            raise ValueError("Invalid KATANA profile file")
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        if doc["files"][name]["sha256"]!=digest:
            raise ValueError("KATANA profile digest mismatch")
        output.append(dict(radius=number(section["radius_fraction"],"r/R"),alpha0=outline(data.decode("utf-8-sig")),
                           sha256=digest))
    return output


def build(sections, source, cd0=.012, quadratic=.018):
    cd0,quadratic=number(cd0,"Cd0"),number(quadratic,"drag factor")
    if not 0<cd0<=1 or not 0<=quadratic<=1:
        raise ValueError("Use 0 < Cd0 <= 1 and 0 <= drag factor <= 1")
    # A single rectangular grid. Retain only the common small-angle screening range.
    lo = math.ceil(2*(max(s["alpha0"] for s in sections)-10))
    hi = math.floor(2*(min(s["alpha0"] for s in sections)+10))
    if lo>=hi or (hi-lo+1)*len(sections)>32768:
        raise ValueError("No usable common angle range or too many section rows")
    rows = []
    for section in sections:
        for k in range(lo,hi+1):
            cl=2*math.pi*math.radians(k/2-section["alpha0"])
            rows.append((section["radius"],1,0,k/2,cl,cd0+quadratic*cl**2))
    label=f"Thin airfoil | {source} | Cd={cd0:g}+{quadratic:g} Cl^2 | constant Re/Mach"
    grid=PolarGrid(dict(source=label,rows=rows)).data
    buf=io.StringIO()
    csv.writer(buf,lineterminator="\n").writerows([HEADER,*grid["rows"]])
    return dict(grid=grid,csv=buf.getvalue(),sections=sections,cd0=cd0,quadratic=quadratic)


def generate(code=None, text=None, cd0=.012, quadratic=.018):
    if (code is None)==(text is None):
        raise ValueError("Choose a NACA code or an airfoil file")
    if code is not None:
        return build([dict(radius=0,alpha0=naca(code))],"NACA "+code,cd0,quadratic)
    alpha=outline(text)
    digest=hashlib.sha256(text.encode()).hexdigest()
    return build([dict(radius=0,alpha0=alpha,sha256=digest)],"XY "+digest,cd0,quadratic)


def katana_csv(result):
    """KATANA bounds even singleton axes. Repeat constant data at the limits."""
    count=len(result["sections"])
    if count>16:
        raise ValueError("KATANA polar import accepts at most 16 radial levels")
    stream=io.StringIO()
    writer=csv.writer(stream,lineterminator="\n")
    writer.writerow(HEADER)
    for r,_,_,a,cl,cd in result["grid"]["rows"]:
        for span in ([0,1] if count==1 else [r]):
            for reynolds in (1,1e9):
                for mach in (0,.65):
                    writer.writerow([span,reynolds,mach,a,cl,cd])
    return stream.getvalue()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--naca")
    group.add_argument("--dat",type=Path)
    group.add_argument("--katana",type=Path)
    p.add_argument("--cd0",type=float,default=.012)
    p.add_argument("--quadratic",type=float,default=.018)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        if args.katana:
            sections=profiles(args.katana)
            result=build(sections,"KATANA XY",args.cd0,args.quadratic)
        else:
            text=args.dat.read_bytes().decode("utf-8-sig") if args.dat else None
            result=generate(args.naca,text,args.cd0,args.quadratic)
        args.out.mkdir(parents=True)
        (args.out/"polar.csv").write_text(result.pop("csv"),encoding="utf-8",newline="\n")
        (args.out/"polar.source.txt").write_text(result["grid"]["source"]+"\n",encoding="utf-8")
        if len(result["sections"])<=16:
            (args.out/"katana-polar.csv").write_text(katana_csv(result),encoding="utf-8",newline="\n")
            (args.out/"katana-polar.source.txt").write_text(result["grid"]["source"]+"\n",encoding="utf-8")
        (args.out/"polar.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(result["grid"]["source"],len(result["grid"]["rows"]),"rows")
    except (OSError,ValueError,TypeError,KeyError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
