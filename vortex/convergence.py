"""Compare a mesh sequence at fixed speed, support, CAD and aerodynamic load."""
import argparse
import hashlib
import json
from pathlib import Path

from .case import number
from .output import csv_text


def read_level(transfer,solution):
    raw = (transfer/"solid-case.json").read_bytes()
    case = json.loads(raw)
    mesh = case["mesh"]
    meta = json.loads((transfer/"transfer.json").read_bytes())
    report = json.loads((solution/"comparison.json").read_bytes())
    sha = hashlib.sha256(raw).hexdigest()
    provenance = mesh["provenance"]
    if (report["schema"]!="vortex.solid-comparison/1" or meta["schema"]!="vortex.anvil/1"
            or report["solid_case_sha256"]!=sha or meta["solid_case_sha256"]!=sha
            or report["inputs_sha256"]!=meta["inputs_sha256"]
            or report["aero_rpm"]!=meta["rpm"] or meta["support_region"]!="ymin" or meta.get("body")
            or report["nodes"]!=len(mesh["nodes"]) or report["elements"]!=len(mesh["tetrahedra"])
            or report["young_pa"]!=case["material"]["young_modulus_pa"]
            or report["poisson"]!=case["material"]["poisson_ratio"]
            or mesh["element_type"]!="C3D10" or not provenance.get("step_sha256")
            or provenance["step_sha256"]!=meta["katana"]["step_sha256"]):
        raise ValueError("Transfer, CAD and solid response must match")
    for name in ("source_force_N","source_moment_Nm"):
        if meta["balance"][name]!=report["balance"][name]:
            raise ValueError("Strip load resultants changed")
    h = number(provenance["geometry"]["mesh_size_m"],"Mesh size")
    if h<=0 or not 0<=number(report["preload_residual"],"Residual")<=1e-5:
        raise ValueError("Invalid mesh size or preload residual")
    key = dict(step=provenance["step_sha256"],strips=meta["selected_strips_sha256"],
               clamp=meta["support_region"],blade=meta["blade"],frame=meta["frame"],
               grip_Nm_rad=report.get("grip_Nm_rad"),orthotropic=report.get("orthotropic"),
               **{k:report[k] for k in ("inputs_sha256","aero_rpm","density_kg_m3","young_pa","poisson")})
    return dict(identity=key,size_m=h,report=report,transfer=transfer)


def _change(reference,value):
    if abs(reference)<1.e-12:
        return None
    return 100*abs(value-reference)/abs(reference)


def _speeds(report):
    speeds = [number(r["preload_rpm"],"Preload rpm") for r in report["rows"]]
    if not speeds or speeds!=sorted(set(speeds)) or speeds[0]<0:
        raise ValueError("Use unique, increasing preload speeds")
    for row in report["rows"]:
        if not 0<=number(row["residual"],"Residual")<=1e-5:
            raise ValueError("Unacceptable equilibrium residual")
        for field in ("solid_axial_m","solid_tangent_m","solid_radial_m"):
            number(row[field],"Tip response")
    return speeds


def study(levels):
    if len(levels)<3:
        raise ValueError("Use at least three mesh sizes")
    ordered = sorted(levels,key=lambda a:-a["size_m"])
    first = ordered[0]
    speeds = _speeds(first["report"])
    rows = []
    previous = None
    for level in ordered:
        r = level["report"]
        if level["identity"]!=first["identity"] or _speeds(r)!=speeds:
            raise ValueError("CAD, loads, speed list, supports and materials must match")
        if previous and (level["size_m"]>=previous["size_m"] or
                         any(r[k]<=previous["report"][k] for k in ("elements","nodes"))):
            raise ValueError("Use distinct progressively refined meshes")
        for j,point in enumerate(r["rows"]):
            row = dict(size_m=level["size_m"],elements=r["elements"],nodes=r["nodes"],
                       mass_kg=number(r["mass_kg"],"Mass"),solid_case_sha256=r["solid_case_sha256"],
                       preload_rpm=point["preload_rpm"],residual=point["residual"])
            for axis in ("axial","tangent","radial"):
                k = "solid_"+axis+"_m"
                row[k] = point[k]
                row[axis+"_change_pct"] = (_change(point[k],previous["report"]["rows"][j][k])
                                           if previous else None)
            rows.append(row)
        previous = level
    trends = []
    for j,speed in enumerate(speeds):
        series = rows[j::len(speeds)]
        increments = [b["solid_axial_m"]-a["solid_axial_m"] for a,b in zip(series,series[1:])]
        trends.append(dict(preload_rpm=speed,finest_axial_m=series[-1]["solid_axial_m"],
                           finest_change_pct=series[-1]["axial_change_pct"],
                           monotone=min(increments)>=0 or max(increments)<=0,
                           last_step_shrinks=abs(increments[-1])<abs(increments[-2])))
    return dict(schema="vortex.mesh-study/1",identity=first["identity"],rows=rows,trends=trends,
                scope="Successive changes relative to the finer response. No continuum accuracy bound.")


def cross_check(level,band_gib,progress=None):
    r = level["report"]
    if r.get("grip_Nm_rad") is not None or r.get("orthotropic") is not None:
        raise ValueError("The independent check supports a fixed isotropic blade only")
    from anvil.solids import SolidCase
    from .alternate import reference
    speeds = _speeds(r)
    if speeds[0]!=0 or speeds[-1]<=0:
        raise ValueError("The independent check requires zero and a positive preload")
    raw = (level["transfer"]/"solid-case.json").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=r["solid_case_sha256"]:
        raise ValueError("Changed transfer")
    result = reference(SolidCase.model_validate_json(raw),r["density_kg_m3"],speeds[-1],
                       max_gib=band_gib,progress=progress)
    result.update(solid_case_sha256=r["solid_case_sha256"],density_kg_m3=r["density_kg_m3"])
    for ref,pt in zip(result["rows"],(r["rows"][0],r["rows"][-1]),strict=True):
        ref["axial_difference_m"] = ref["solid_axial_m"]-pt["solid_axial_m"]
        ref["axial_difference_pct"] = _change(pt["solid_axial_m"],ref["solid_axial_m"])
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--level",nargs=2,action="append",type=Path,required=True,metavar=("TRANSFER","SOLUTION"))
    p.add_argument("--cross-check",action="store_true",help="independent solve on the coarsest mesh")
    p.add_argument("--band-gib",type=float,default=6.,help="limit on Cholesky band allocation only")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Use a fresh output directory")
        levels = [read_level(*pair) for pair in args.level]
        result = study(levels)
        if args.cross_check:
            level = max(levels,key=lambda a:a["size_m"])
            result["reference"] = cross_check(level,args.band_gib,lambda msg:print(msg,flush=True))
        args.out.mkdir(parents=True)
        (args.out/"mesh-study.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf8")
        (args.out/"refinement.csv").write_text(csv_text(result["rows"]),encoding="utf8",newline="")
        print(json.dumps(result["trends"]))
    except (ValueError,KeyError,ImportError,OSError,ArithmeticError,MemoryError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
