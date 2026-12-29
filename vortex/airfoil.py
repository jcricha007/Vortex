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


def _profile(text):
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
    # Lednicer DAT lists separate upper and lower surfaces from LE to TE.
    if not katana and lines and len(lines[0].split()) == 2:
        counts = [float(v) for v in lines[0].split()]
        if all(x >= 3 and x.is_integer() for x in counts):
            n, m = map(int, counts)
            if len(lines) != n+m+1 or any(len(s.split()) != 2 for s in lines[1:]):
                raise ValueError("Lednicer surface counts do not match the airfoil points")
            if not np.allclose(list(map(float, lines[1].split())), list(map(float, lines[n+1].split())),
                               atol=1e-7, rtol=0):
                raise ValueError("Lednicer surfaces need a common leading edge")
            lines = lines[n:0:-1] + lines[n+2:]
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
    return np.column_stack((x,z)),grid,(top+bottom)/2


def outline(text):
    _,grid,mean = _profile(text)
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


def skin_friction(reynolds):
    """Mean smooth-plate Cf. Join laminar and turbulent branches at Re = 500,000."""
    transition = 5e5
    if reynolds <= transition:
        return 1.328 / math.sqrt(reynolds)
    delta = .074 * transition**.8 - 1.328 * math.sqrt(transition)
    return .074 / reynolds**.2 - delta / reynolds


def _result(rows, label, sections, **meta):
    grid = PolarGrid(dict(source=label, rows=rows)).data
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows([HEADER, *grid["rows"]])
    return dict(grid=grid, csv=buf.getvalue(), sections=sections, **meta)


def build(sections, source, cd0=.012, quadratic=.018, reynolds=None):
    cd0,quadratic=number(cd0,"Cd0"),number(quadratic,"drag factor")
    if not 0<cd0<=1 or not 0<=quadratic<=1:
        raise ValueError("Use 0 < Cd0 <= 1 and 0 <= drag factor <= 1")
    # A single rectangular grid. Retain only the common small-angle screening range.
    lo = math.ceil(2*(max(s["alpha0"] for s in sections)-10))
    hi = math.floor(2*(min(s["alpha0"] for s in sections)+10))
    levels = [1]
    if reynolds is not None:
        if not isinstance(reynolds, (list, tuple)) or not 2 <= len(reynolds) <= 32:
            raise ValueError("Enter 2 to 32 distinct Reynolds levels")
        levels = sorted(number(v, "Reynolds number") for v in reynolds)
        if len(set(levels)) != len(levels) or not 1e4 <= levels[0] < levels[-1] <= 1e7:
            raise ValueError("Use distinct Reynolds levels from 10000 to 10000000")
    if lo>=hi or (hi-lo+1)*len(sections)*len(levels)>32768:
        raise ValueError("No usable common angle range or too many section rows")
    rows = []
    for section in sections:
        for re_value in levels:
            correction = 2*(skin_friction(re_value)-skin_friction(1e5)) if reynolds else 0.
            if cd0 + correction <= 0:
                raise ValueError("Cd0 at Re 100000 gives nonpositive drag at a requested level")
            for k in range(lo,hi+1):
                cl=2*math.pi*math.radians(k/2-section["alpha0"])
                rows.append((section["radius"],re_value,0,k/2,cl,cd0+correction+quadratic*cl**2))
    mode = "smooth plate Re drag, Cd0 at 100000" if reynolds else "constant Re/Mach"
    label=f"Thin airfoil | {source} | Cd={cd0:g}+{quadratic:g} Cl^2 | {mode}"
    return _result(rows, label, sections, cd0=cd0, quadratic=quadratic, reynolds=levels if reynolds else None)


def generate(code=None, text=None, cd0=.012, quadratic=.018, reynolds=None):
    if (code is None)==(text is None):
        raise ValueError("Choose a NACA code or an airfoil file")
    if code is not None:
        return build([dict(radius=0,alpha0=naca(code))],"NACA "+code,cd0,quadratic,reynolds)
    alpha=outline(text)
    digest=hashlib.sha256(text.encode()).hexdigest()
    return build([dict(radius=0,alpha0=alpha,sha256=digest)],"XY "+digest,cd0,quadratic,reynolds)


def xfoil_family(paths):
    """Read fixed-Re, incompressible XFOIL polar files without synthesizing missing angles."""
    if not 2 <= len(paths) <= 32:
        raise ValueError("Choose 2 to 32 XFOIL polar files")
    rows, sources = [], []
    family = None
    for path in paths:
        raw = path.read_bytes()
        text = raw.decode("utf-8-sig")
        name = re.search(r"Calculated polar for:\s*([^\r\n]+)", text, re.I)
        setup = re.search(r"Mach\s*=\s*([\d.]+)\s+Re\s*=\s*([\d.]+)\s*[eE]\s*([+-]?\d+)\s+Ncrit\s*=\s*([\d.]+)", text)
        columns = re.search(r"^\s*alpha\s+CL\s+CD\s+.*$", text, re.M | re.I)
        if not (name and setup and columns) or float(setup[1]) != 0:
            raise ValueError("Expected labeled XFOIL polar files at Mach zero")
        key = (name[1].strip(), float(setup[4]))
        if family is not None and family != key:
            raise ValueError("Use the same airfoil and Ncrit for all Reynolds levels")
        family = key
        level = float(setup[2]+"e"+setup[3])
        if any(s["reynolds"] == level for s in sources):
            raise ValueError("Repeated Reynolds level")
        data = []
        for line in text[columns.end():].splitlines():
            if not line.strip() or not line.strip("- \t"):
                continue
            parts = line.split()
            if len(parts) < 3:
                raise ValueError("Incomplete XFOIL coefficient row")
            data.append((0, level, 0, *map(float, parts[:3])))
        if len(data) < 2:
            raise ValueError("Each XFOIL file requires at least two angles")
        rows.extend(data)
        sources.append(dict(reynolds=level, sha256=hashlib.sha256(raw).hexdigest()))
    label = f"XFOIL | {family[0]} | Ncrit {family[1]:g} | Mach 0 | {len(paths)} Reynolds levels"
    return _result(rows, label, [dict(radius=0, sources=sources)], reynolds=sorted(s["reynolds"] for s in sources))


def katana_csv(result):
    """KATANA bounds singleton axes. Preserve actual Reynolds levels when present."""
    count=len(result["sections"])
    if count>16:
        raise ValueError("KATANA polar import accepts at most 16 radial levels")
    if len(result.get("reynolds") or [])>32:
        raise ValueError("KATANA polar import accepts at most 32 Reynolds levels")
    stream=io.StringIO()
    writer=csv.writer(stream,lineterminator="\n")
    writer.writerow(HEADER)
    for r,level,_,a,cl,cd in result["grid"]["rows"]:
        for span in ([0,1] if count==1 else [r]):
            for reynolds in ([level] if result.get("reynolds") else (1,1e9)):
                for mach in (0,.65):
                    writer.writerow([span,reynolds,mach,a,cl,cd])
    return stream.getvalue()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--naca")
    group.add_argument("--dat",type=Path)
    group.add_argument("--katana",type=Path)
    group.add_argument("--xfoil",type=Path,nargs="+",help="fixed Re, Mach 0 XFOIL polar files")
    group.add_argument("--measured",type=Path,help="single-airfoil sweep CSV or UIUC LSAT DRG")
    p.add_argument("--re",type=float,nargs="+",help="smooth plate drag levels, Cd0 anchored at Re 100000")
    p.add_argument("--re-law", choices=("log","inverse-sqrt"), default="log")
    p.add_argument("--cd0",type=float,default=.012)
    p.add_argument("--quadratic",type=float,default=.018)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        if args.re_law != "log" and not args.measured:
            raise ValueError("Use --re-law with measured data")
        if args.measured:
            from .experimental import measured
            if args.re or args.cd0 != .012 or args.quadratic != .018:
                raise ValueError("Measured sweeps supply Reynolds levels and drag")
            result=measured(args.measured.read_bytes().decode("utf-8"),args.measured.name,args.re_law)
        elif args.xfoil:
            if args.re or args.cd0 != .012 or args.quadratic != .018:
                raise ValueError("XFOIL supplies Reynolds levels and drag")
            result=xfoil_family(args.xfoil)
        elif args.katana:
            sections=profiles(args.katana)
            result=build(sections,"KATANA XY",args.cd0,args.quadratic,args.re)
        else:
            text=args.dat.read_bytes().decode("utf-8-sig") if args.dat else None
            result=generate(args.naca,text,args.cd0,args.quadratic,args.re)
        args.out.mkdir(parents=True)
        (args.out/"polar.csv").write_text(result.pop("csv"),encoding="utf-8",newline="\n")
        (args.out/"polar.source.txt").write_text(result["grid"]["source"]+"\n",encoding="utf-8")
        export_rows = len(result["grid"]["rows"]) * (4 if len(result["sections"]) == 1 else 2)
        if (len(result["sections"])<=16 and export_rows <= 32768 and len(result.get("reynolds") or [])<=32
                and len({r[3] for r in result["grid"]["rows"]}) <= 721):
            (args.out/"katana-polar.csv").write_text(katana_csv(result),encoding="utf-8",newline="\n")
            (args.out/"katana-polar.source.txt").write_text(result["grid"]["source"]+"\n",encoding="utf-8")
        (args.out/"polar.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(result["grid"]["source"],len(result["grid"]["rows"]),"rows")
    except (OSError,ValueError,TypeError,KeyError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
