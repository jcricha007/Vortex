"""Map one eligible hover point onto all independently meshed KATANA blades."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .anvil import export,read_run,verify_cad
from .output import csv_text


def eligible(run,case):
    """Require the direct section check as well as the converged run and map record."""
    data = json.loads((run.parent/"map.json").read_bytes())
    points = [r for r in data["rows"] if r["point"]==run.name]
    if data["schema"]!="vortex.hover-map/1" or len(points)!=1 or len(case.stages())!=1:
        raise ValueError("Select an isolated point from a hover map")
    p = points[0]
    if (p["status"]!="eligible" or p["review_strips"] or p["rpm"]!=case.rpm or not case.polar_grid
            or ("resolutions" in data and (len(data["resolutions"])<2 or
                p.get("resolution_status")!=["eligible"]*len(data["resolutions"])))
            or p["collective_deg"]!=case.collective_deg or p["hash"]!=case.polar_grid["sha256"]
            or p["case_sha256"]!=hashlib.sha256((run/"case.json").read_bytes()).hexdigest()):
        raise ValueError("Map point needs review or has changed")
    with (run/"rings.csv").open(encoding="utf8") as f,(run/"queries.csv").open(encoding="utf8") as g:
        rings,queries = list(csv.DictReader(f)),list(csv.DictReader(g))
    if not len(rings)==len(queries)==p["queries"]==p["covered"]:
        raise ValueError("Incomplete strip coverage")
    for r,q in zip(rings,queries,strict=True):
        if (r["polar_limited"]!="False" or q["covered"]!="True" or float(r["axial_m_s"])<0
                or not all(.8<=float(x)<=1 for x in (r["polar_confidence"],q["confidence_direct"]))
                or any(float(r[k])!=float(q["r_R" if k=="r_over_R" else k])
                       for k in ("r_over_R","Re","alpha_deg","dT_N","dQ_Nm"))):
            raise ValueError("Clipped, reversed, unmatched or low-confidence strip")
    return p


def identify(mesh,rotor):
    """Determine blade index and the actual root plane irrespective of CAD body ordering."""
    xyz = np.asarray(mesh.nodes)
    root = rotor.sections[0][0]*rotor.radius_m
    tol = 1.e-6*rotor.radius_m
    matches = []
    for i in range(rotor.blade_count):
        a = np.deg2rad(rotor.phase_deg)+2*np.pi*i/rotor.blade_count
        projection = xyz @ [-np.sin(a),np.cos(a),0.]
        if abs(projection.min()-root)>tol or abs(projection.max()-rotor.radius_m)>tol:
            continue
        groups = {}
        for region in mesh.face_regions:
            nodes = mesh.region_nodes(region)
            if len(nodes)>=3 and abs(projection[nodes]-root).max()<=tol:
                groups[tuple(sorted(set(nodes)))] = region
        if len(groups)==1:
            matches.append((i+1,next(iter(groups.values()))))
    if len(matches)!=1:
        raise ValueError("Need exactly one matching blade and planar root face")
    return matches[0]


def assembly_balance(audits,thrust,torque):
    # Air-on-blade reactions, reflected into KATANA XYZ. Equal loading cancels
    # all in-plane force and bending components across a complete rotor.
    terms = [r["balance"]["applied_force_N"]+r["balance"]["applied_moment_Nm"] for r in audits]
    net = np.sum(terms,axis=0)
    expected = np.array([0.,0.,thrust,0.,0.,-torque])
    if not np.allclose(net,expected,rtol=1.e-9,atol=1.e-9):
        raise ValueError("Assembled rotor reactions differ from aerodynamic thrust or shaft torque")
    return dict(resultant=net.tolist(),expected=expected.tolist(),max_error=float(max(abs(net-expected))))


def transfer(run,folder,paths,out,*,young_pa,poisson,max_distance):
    from anvil.solids import SolidMesh
    if out.exists():
        raise ValueError("Choose a new output directory")
    rotor,_,_,_ = read_run(run)
    point = eligible(run,rotor)
    if len(paths)!=rotor.blade_count or rotor.blade_count<2:
        raise ValueError("Supply one independent solid mesh per blade of a multi-blade rotor")
    plan = {}
    bodies = set()
    for path in paths:
        mesh = SolidMesh.model_validate_json(path.read_bytes())
        info = mesh.provenance
        receipt = verify_cad(folder,rotor,info)
        if receipt["cad_pose_hash"]!=point["pose"]:
            raise ValueError("Map and CAD pose disagree")
        blade,root = identify(mesh,rotor)
        body = info.get("selected_body_index")
        if type(body) is not int or body in bodies or blade in plan:
            raise ValueError("Duplicate or unidentified blade body")
        bodies.add(body)
        err = info["mesh_volume_m3"]/info["cad_volume_m3"]-1
        if not abs(err)<=.02:
            raise ValueError("Mesh volume outside the 2% CAD tolerance")
        plan[blade] = (path,root,body,100*err,info["geometry"]["mesh_size_m"])
        del mesh
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        folder_out = Path(temp)/"rotor"
        folder_out.mkdir()
        audits,details = [],[]
        for blade,(path,root,body,err,size) in sorted(plan.items()):
            audit = export(run,folder_out/f"blade-{blade}",mesh=path,katana=folder,blade=blade,
                           support=root,young_pa=young_pa,poisson=poisson,max_distance=max_distance,posed=True)
            audits.append(audit)
            details.append(dict(blade=blade,body_index=body,root=root,volume_error_pct=err,mesh_size_m=size,
                                elements=audit["elements"],nodes=audit["nodes"],loaded=audit["loaded_nodes"],
                                fixed=audit["supported_nodes"],maximum_shift_m=audit["placement"]["maximum_shift_m"],
                                max_patch_gain=max(p["amplification"] for p in audit["patches"]),
                                max_nearest_m=max(p["nearest_m"] for p in audit["patches"]),
                                balance=audit["balance"],case_sha256=audit["solid_case_sha256"],
                                mesh_sha256=audit["structural_input_sha256"]))
        balance = assembly_balance(audits,point["thrust_N"],point["torque_Nm"])
        data = dict(schema="vortex.rotor-transfer/1",source=point,blades=details,balance=balance,
                    step_sha256=receipt["step_sha256"],young_pa=young_pa,poisson=poisson,
                    scope="Static aerodynamic reactions only. Posed quarter chord and ideal planar clamp. "
                          "Isotropic demonstration material. No hub, centrifugal loads, stresses or safety margin.")
        (folder_out/"rotor.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")
        (folder_out/"blades.csv").write_text(csv_text([{k:v for k,v in d.items() if k!="balance"}
                                                       for d in details]),encoding="utf8",newline="")
        folder_out.rename(out)
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("katana",type=Path)
    p.add_argument("--meshes",type=Path,nargs="+",required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--young-pa",type=float,required=True)
    p.add_argument("--poisson",type=float,required=True)
    p.add_argument("--max-distance",type=float,required=True)
    a = p.parse_args()
    try:
        r = transfer(a.run,a.katana,a.meshes,a.out,young_pa=a.young_pa,poisson=a.poisson,max_distance=a.max_distance)
        print(len(r["blades"]),"blades checked",r["balance"])
    except (OSError,KeyError,ValueError,ArithmeticError,ImportError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
