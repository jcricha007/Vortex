"""Review combined rotor loads along the span and optionally on the native solid mesh."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .displacement import write_fields
from .output import csv_text
from .rotor_loading import local_load, wrench
from .rotor_static import read_blade, resultants


def cuts(xyz,f,root,count):
    """Outboard nodal resultants on radial planes, referenced to the local radial axis."""
    origin = np.asarray(root["root_m"],float)
    radius = np.linalg.norm(origin)
    if not np.isfinite(origin).all() or radius<=0 or origin[2]!=0:
        raise ValueError("Require a finite nonzero planar root")
    radial = origin/radius
    z = np.array([0.,0.,1.])
    axes = np.stack((radial,np.cross(z,radial),z))
    s = (xyz-origin)@radial
    span = float(max(s))
    if not np.isfinite(span) or span<=0 or min(s)<-1.e-6*(radius+span):
        raise ValueError("Invalid blade span")
    order = np.argsort(s)
    stations = s[order]
    all_forces = np.column_stack((f,np.cross(xyz,f)))
    sums = np.cumsum(all_forces[order[::-1]],axis=0)[::-1]
    rows = []
    for i,fraction in enumerate(np.linspace(0.,1.,count)):
        d = fraction*span
        # The root includes directly restrained loads. The final cut clears the tip.
        if i==count-1:
            outboard = np.zeros(6)
        else:
            index = int(np.searchsorted(stations,d,side="right")) if i else 0
            outboard = sums[index]
        values = local_load(outboard,axes,origin+d*radial)
        if i==0 and any(not np.isclose(v,root["combined"][k],rtol=1.e-9,atol=1.e-9) for k,v in values.items()):
            raise ValueError("Root section disagrees with blade transfer")
        rows.append(dict(blade=root["blade"],span_fraction=float(fraction),radius_m=radius+d,**values))
    return rows


def fields(path,case,record,forces):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=record["field_sha256"]:
        raise ValueError("Changed static field")
    xyz = np.asarray(case.mesh.nodes)
    with np.load(path,allow_pickle=False) as data:
        u = data["displacement_m"]
        fixed = data["root_node"]
        support = data["reaction_N"]
    if (u.shape!=xyz.shape or not np.isfinite(u).all() or
            not np.array_equal(fixed,sorted(s.node for s in case.supports)) or
            fixed.dtype.kind not in "iu" or support.shape!=(len(fixed),3) or np.any(u[fixed])):
        raise ValueError("Invalid static field or root")
    peak = np.linalg.norm(u,axis=1)
    if (not np.isclose(max(peak),record["max_displacement_m"],rtol=1.e-10,atol=1.e-12)
            or not np.allclose(resultants(xyz[fixed],support),record["reactions"],rtol=1.e-9,atol=1.e-9)
            or not np.allclose(resultants(xyz,forces),record["applied"],rtol=1.e-9,atol=1.e-9)
            or not np.isclose(.5*np.sum(u*forces),record["half_work_J"],rtol=1.e-9,atol=1.e-12)):
        raise ValueError("Field does not reproduce the static report")
    force = np.zeros_like(forces)
    force[fixed] = support
    return dict(linear_displacement_m=u,root_reaction_N=force)


def review(folder,out,*,stations=21,static=None,vtu=False):
    from anvil.solids import applied_forces
    if out.exists() or not 2<=stations<=501:
        raise ValueError("Choose a new folder and 2 to 501 cuts")
    raw = (folder/"rotor.json").read_bytes()
    rotor = json.loads(raw)
    blades = rotor["blades"]
    if (rotor["schema"]!="vortex.rotor-transfer/2" or len(blades)<2 or
            [b["blade"] for b in blades]!=list(range(1,len(blades)+1))):
        raise ValueError("Expected a complete combined transfer")
    if static is not None:
        record = json.loads((static/"static.json").read_bytes())
        if (record["schema"]!="vortex.rotor-static/1" or record["rotor_sha256"]!=hashlib.sha256(raw).hexdigest()
                or len(record["blades"])!=len(blades)):
            raise ValueError("Static results belong to a different transfer")
    out.parent.mkdir(parents=True,exist_ok=True)
    rows = []
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/"review"
        stage.mkdir()
        for b,r in zip(blades,rotor["loading"]["roots"],strict=True):
            i = b["blade"]
            case = read_blade(folder,rotor,b)
            xyz = np.asarray(case.mesh.nodes)
            f = applied_forces(case)
            if i!=r["blade"] or not np.allclose(resultants(xyz,f),wrench(b["balance"]),rtol=1.e-9,atol=1.e-9):
                raise ValueError("Unexpected blade or loads")
            rows.extend(cuts(xyz,f,r,stations))
            vectors = dict(applied_force_N=f)
            scalars = dict(force_magnitude_N=np.linalg.norm(f,axis=1))
            meta = dict(blade=i,rpm=rotor["source"]["rpm"])
            if static is not None:
                result = record["blades"][i-1]
                if result["blade"]!=i or result["case_sha256"]!=b["case_sha256"]:
                    raise ValueError("Unmatched static result")
                vectors.update(fields(static/f"blade-{i}.npz",case,result,f))
                scalars["linear_magnitude_mm"] = np.linalg.norm(vectors["linear_displacement_m"],axis=1)*1000
                scalars["reaction_magnitude_N"] = np.linalg.norm(vectors["root_reaction_N"],axis=1)
                meta["review_large_motion"] = int(result["review_large_motion"])
            if vtu:
                write_fields(stage/f"blade-{i}.vtu",case.mesh,vectors,scalars,meta)
        (stage/"sections.csv").write_text(csv_text(rows),encoding="utf8",newline="")
        stage.rename(out)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--stations",type=int,default=21)
    p.add_argument("--static",type=Path,help="rotor_static results saved with --fields")
    p.add_argument("--vtu",action="store_true",help="write per-blade VTK volumes")
    try:
        print(len(review(**vars(p.parse_args()))),"section records")
    except (ValueError,KeyError,RuntimeError,ImportError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
