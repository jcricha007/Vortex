"""Run a matched RPM and collective map from separate posed KATANA exports."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path

from .case import number
from .low_re import calculate,envelope
from .output import csv_text,records
from .sectionmodel import build


def flow_inputs(c):
    return {k:getattr(c,k) for k in ("radius_m","axial_m_s","phase_deg","root_cutout","domain_scale",
                                      "eddy_viscosity_ratio","viscosity_m2_s","speed_of_sound_m_s")}


def disk_limits(rings):
    """Locate the most negative axial velocity and any incidence clipping."""
    axial = rings["axial_m_s"]
    i = min(range(len(axial)),key=axial.__getitem__)
    return dict(min_axial_m_s=float(axial[i]),min_axial_r_R=float(rings["r_over_R"][i]),
                reversed_strips=sum(v<0 for v in map(float,axial)),
                limited_strips=sum(map(bool,rings["polar_limited"])),
                min_alpha_deg=float(min(rings["alpha_deg"])),max_alpha_deg=float(max(rings["alpha_deg"])))


def plan(folders,rpms,limits,cells,tip,max_steps=15000,alpha=(-6,16)):
    if not 1<=len(folders)<=12 or not 1<=len(rpms)<=16 or len(folders)*len(rpms)>100:
        raise ValueError("Use 1–12 poses, 1–16 speeds and at most 100 operating points")
    speeds = sorted(number(x,"RPM") for x in rpms)
    if len(set(speeds))!=len(speeds):
        raise ValueError("Supply distinct speeds")
    entries = []
    pitches,poses = set(),set()
    for folder in folders:
        c,req = envelope(folder,limits,alpha)
        if c.axial_m_s!=0:
            raise ValueError("Hover maps require zero axial speed")
        key = (req["geometry_hash"],c.sections,flow_inputs(c),c.rotation,c.blade_count,c.density_kg_m3,
               tuple(s["sha256"] for s in req["sections"]))
        if entries and key!=identity:
            raise ValueError("Map requires the same geometry, profiles, fluid and rotation at every pose")
        identity = key
        if c.collective_deg in pitches or req["pose_hash"] in poses:
            raise ValueError("Use distinct collective angles with distinct CAD poses")
        pitches.add(c.collective_deg)
        poses.add(req["pose_hash"])
        c = replace(c,cells_per_radius=cells,max_steps=max_steps,wake_enabled=False,tip_subdivisions=tip,
                    source_notes=[*c.source_notes,"Illustrative isolated hover map. Confirm controls and hand."])
        for speed in speeds:
            replace(c,rpm=speed)  # Validate every point before the first solve.
        entries.append((folder,c,req,speeds))
    return sorted(entries,key=lambda x:x[1].collective_deg)


def run_pose(job):
    import neuralfoil
    out,index,(folder,c,req,speeds) = job
    model,_ = build(neuralfoil,folder,req)
    batch = []
    for j,speed in enumerate(speeds):
        target = out/f"point-{index*len(speeds)+j:03d}"
        case,result,row,queries = calculate(neuralfoil,folder,replace(c,rpm=speed),model)
        row.update(point=target.name,pose=req["pose_hash"],rotation=c.rotation,**disk_limits(result["rings"]),
                   min_Re=min(q["Re"] for q in queries),max_Re=max(q["Re"] for q in queries),
                   torque_Nm=result["summary"]["torque_Nm"],tip_mach=case.tip_mach,
                   thrust_per_kW=row["thrust_N"]*1000/row["power_W"] if row["status"]=="eligible" else None)
        files = records(result)
        files["queries.csv"] = csv_text(queries)
        row["queries_sha256"] = hashlib.sha256(files["queries.csv"].encode()).hexdigest()
        row["case_sha256"] = hashlib.sha256(files["case.json"].encode()).hexdigest()
        target.mkdir()
        for name,content in files.items():
            (target/name).write_bytes(content.encode())
        batch.append(row)
        print(target.name,speed,c.collective_deg,row["status"],flush=True)
    return batch


def study(folders,rpms,out,limits,cells=24,tip=4,jobs=1,max_steps=15000,alpha=(-6,16)):
    entries = plan(folders,rpms,limits,cells,tip,max_steps,alpha)
    if type(jobs) is not int or not 1<=jobs<=8:
        raise ValueError("Choose from one to eight workers")
    out.mkdir(parents=True)
    tasks = [(out,i,entry) for i,entry in enumerate(entries)]
    if jobs==1:
        rows = [r for task in tasks for r in run_pose(task)]
    else:
        with ProcessPoolExecutor(max_workers=min(len(tasks),jobs)) as pool:
            rows = [r for batch in pool.map(run_pose,tasks) for r in batch]
    _,base,req,speeds = entries[0]
    import neuralfoil
    report = dict(schema="vortex.hover-map/1",name=base.name,geometry=req["geometry_hash"],
                  speeds=speeds,collectives=[e[1].collective_deg for e in entries],rows=rows,
                  cells_per_radius=cells,tip_subdivisions=tip,limits=limits,blade_count=base.blade_count,
                  density_kg_m3=base.density_kg_m3,rotation=base.rotation,flow_inputs=flow_inputs(base),
                  max_steps=base.max_steps,alpha_limits=list(alpha),
                  section_model=f"NeuralFoil {neuralfoil.__version__} medium checked with small, Ncrit 9, Mach 0",
                  scope="Illustrative isolated hover. Only eligible results may be compared. "
                        "Unconfirmed controls and direction. No measured performance or structural limits.")
    (out/"map.json").write_text(json.dumps(report,allow_nan=False,indent=2),encoding="utf8")
    (out/"map.csv").write_text(csv_text(rows),encoding="utf8",newline="")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("poses",type=Path,nargs="+")
    p.add_argument("--rpm",type=float,nargs="+",required=True)
    p.add_argument("--re",type=float,nargs=2,required=True)
    p.add_argument("--cells",type=int,default=24)
    p.add_argument("--tip-subdivisions",type=int,default=4)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--max-steps",type=int,default=15000)
    p.add_argument("--alpha",type=int,nargs=2,default=(-6,16),metavar=("MIN","MAX"),
                   help="extend the section grid in whole degrees while keeping half-degree spacing")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        study(args.poses,args.rpm,args.out,args.re,args.cells,args.tip_subdivisions,args.jobs,args.max_steps,args.alpha)
    except (ValueError,OSError,ArithmeticError,KeyError,ImportError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
