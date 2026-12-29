"""Map one eligible hover point onto all independently meshed KATANA blades."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .anvil import export,read_run,verify_cad
from .output import csv_text
from .map_source import eligible
from .rotor_loading import reduce_loads,root_table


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


def transfer(run,folder,paths,out,*,young_pa,poisson,max_distance,body_density=None,
             blade_mass_kg=None,angular_accel=0.,gravity=(0.,0.,0.),acceleration=(0.,0.,0.)):
    from anvil.solids import SolidMesh
    if out.exists():
        raise ValueError("Choose a new output directory")
    inertial = body_density is not None or blade_mass_kg is not None
    if not inertial and (angular_accel or any(gravity) or any(acceleration)):
        raise ValueError("Inertial terms require mass or density")
    if body_density is not None and blade_mass_kg is not None:
        raise ValueError("Specify only one mass basis")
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
                           support=root,young_pa=young_pa,poisson=poisson,max_distance=max_distance,posed=True,
                           body_density=body_density,blade_mass_kg=blade_mass_kg,angular_accel=angular_accel,
                           gravity=gravity,acceleration=acceleration)
            audits.append(audit)
            details.append(dict(blade=blade,body_index=body,root=root,volume_error_pct=err,mesh_size_m=size,
                                elements=audit["elements"],nodes=audit["nodes"],loaded=audit["loaded_nodes"],
                                fixed=audit["supported_nodes"],maximum_shift_m=audit["placement"]["maximum_shift_m"],
                                max_patch_gain=max(p["amplification"] for p in audit["patches"]),
                                max_nearest_m=max(p["nearest_m"] for p in audit["patches"]),
                                balance=audit["balance"],case_sha256=audit["solid_case_sha256"],
                                mesh_sha256=audit["structural_input_sha256"]))
        aerodynamic = [dict(balance=a["aerodynamic_balance"]) for a in audits] if inertial else audits
        balance = assembly_balance(aerodynamic,point["thrust_N"],point["torque_Nm"])
        data = dict(schema="vortex.rotor-transfer/1",source=point,blades=details,balance=balance,
                    step_sha256=receipt["step_sha256"],young_pa=young_pa,poisson=poisson,
                    scope="Static aerodynamic reactions only. Posed quarter chord and ideal planar clamp. "
                          "Isotropic demonstration material. No hub, centrifugal loads, stresses or safety margin.")
        if inertial:
            total = reduce_loads(rotor,point,audits)
            data.pop("balance")
            data.update(schema="vortex.rotor-transfer/2",aerodynamic_balance=balance,loading=total,
                        blade_mass_kg=blade_mass_kg,body_density_kg_m3=body_density,
                        scope="Combined aerodynamic and rigid-body snapshot. Uniform mass distribution. "
                              "Ideal root clamps. No hub, transient response, stress or safety margin.")
            (folder_out/"root-loads.csv").write_text(csv_text(root_table(total)),encoding="utf8",newline="")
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
    basis = p.add_mutually_exclusive_group()
    basis.add_argument("--body-density",type=float,help="uniform solid density in kg/m3")
    basis.add_argument("--blade-mass-kg",type=float,help="uniformly distributed mass per blade")
    p.add_argument("--angular-accel",type=float,default=0.,help="rad/s², positive for spin-up")
    p.add_argument("--gravity",nargs=3,type=float,default=(0.,)*3,help="KATANA XYZ in m/s²")
    p.add_argument("--acceleration",nargs=3,type=float,default=(0.,)*3,help="hub acceleration XYZ in m/s²")
    a = p.parse_args()
    try:
        r = transfer(a.run,a.katana,a.meshes,a.out,young_pa=a.young_pa,poisson=a.poisson,max_distance=a.max_distance,
                     body_density=a.body_density,blade_mass_kg=a.blade_mass_kg,angular_accel=a.angular_accel,
                     gravity=a.gravity,acceleration=a.acceleration)
        print(len(r["blades"]),"blades checked",r["loading"]["applied"] if "loading" in r else r["balance"])
    except (OSError,KeyError,ValueError,ArithmeticError,ImportError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
