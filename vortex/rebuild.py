"""Rebuild one scheduled design as a new KATANA project and recheck its steady loads."""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .case import Case
from .design import assessor,rank,_posed,_rings
from .katana import convert,export,use_checkout
from .optimize import candidate,GEOMETRY
from .output import records
from .schedule import margins,select,validate
from .solver import Run
from .study import stats
from .surface import assembly


def rebuild(record,report,index):
    """Require a direct, one-to-one mapping of authored radial stations."""
    if report.get("schema")!="vortex.design/1" or not report.get("geometry_hash"):
        raise ValueError("Use a KATANA-backed design report")
    base = Case.parse(report["baseline"])
    plan = report["plan"]
    validate(base,plan)
    winner = rank(report["rows"])
    best = report["best"]
    if (not winner or type(best)!=int or not 1<=best<=len(report["studies"])
            or winner["design"]!=best):
        raise ValueError("No consistent, selected design")
    scheduled = report["studies"][best-1]
    if report["design_space"].get("elastic") or scheduled.get("elastic"):
        raise ValueError("For CAD regeneration use a rigid design report. Elastic twist is a loaded state.")
    if (scheduled["status"]!="selected" or type(index)!=int
            or not 1<=index<=len(scheduled["selected"])):
        raise ValueError("Choose a selected schedule point by its one-based index")
    selected = scheduled["selected"]
    fine = "verify_cells_per_radius" in plan
    trials = scheduled["verification" if fine else "rows"]
    path,reason = select(trials,plan)
    if (scheduled["plan"]!=plan or reason or path!=scheduled["search_trials"] or
            selected!=[r for r in trials if r["trial"] in path] or len(selected)!=len(path)
            or not np.isclose(winner["upper_Wh"],sum(p["upper_Wh"] for p in selected))):
        raise ValueError("Selected controls differ from the scheduled path")
    point = selected[index-1]
    condition = plan["conditions"][index-1]
    low,high = plan["collective_deg"]
    if (point["condition"]!=index or point["verification"]!=fine or point["rpm"] not in plan["rpms"]
            or not low<=point["collective_deg"]<=high or point["required_N"]!=condition["thrust_N"]
            or point["cells_per_radius"]!=plan.get("verify_cells_per_radius",base.cells_per_radius)
            or any(point[k]!=condition[k] for k in ("axial_m_s","density_kg_m3","duration_s"))):
        raise ValueError("Command or condition does not match the plan")
    original,rings,receipt,project,op = convert(record,base.collective_deg,cells=base.cells_per_radius)
    from katana_app.session import Document
    if (original!=base or receipt["geometry_hash"]!=report["geometry_hash"] or
            "Initial CAD pose "+receipt["cad_pose_hash"] not in base.source_notes):
        raise ValueError("Source KATANA project does not match the original geometry and pose")
    if (len(project.stations)!=len(base.sections) or project.root_offset_mm or project.precone_deg
            or not np.allclose([s.radius_fraction for s in project.stations],
                               [r for r,_,_ in base.sections],rtol=0,atol=1e-10)):
        raise ValueError("Rebuild requires one authored station per radial section without offset or precone")
    if project.polar_data or base.polar or base.polar_grid or base.zero_lift_deg:
        raise ValueError("Renew section evidence separately before changing a polar-backed project")
    choice = {k:winner[k] for k in GEOMETRY}
    variant = report["design_space"]["variants"][best-2] if best>1 else {}
    if choice!={**GEOMETRY,**variant}:
        raise ValueError("Selected geometry differs from the design space")
    shape = candidate(base,choice)
    if shape!=replace(Case.parse(scheduled["case"]),source_notes=shape.source_notes):
        raise ValueError("Design stations do not reproduce the scheduled blade")
    stations = tuple(replace(s,chord_mm=chord*1000,twist_deg=angle)
                     for s,(_,chord,angle) in zip(project.stations,shape.sections,strict=True))
    op = replace(op,rpm=point["rpm"],collective_deg=point["collective_deg"],
                 density_kg_m3=point["density_kg_m3"],axial_velocity_m_s=point["axial_m_s"])
    # A fresh document gets its own identity and carries no previous analysis results.
    new = Document(replace(project,stations=stations),op).to_dict()
    check,real,_,_,_ = convert(new,cells=point["cells_per_radius"])
    if not np.allclose(shape.sections,check.sections,rtol=1e-10,atol=1e-12):
        raise ValueError("Native station controls changed the selected geometry")
    x,expected = _posed(base,check,_rings(base,rings[0]))
    y,actual = _rings(check,real[0])
    def centered(profiles):
        return profiles-profiles.mean(axis=1,keepdims=True)
    error = float(np.max(abs(centered(actual)-centered(expected))))
    if not np.allclose(x,y,rtol=0,atol=1e-8) or error>1e-7:
        raise ValueError("Native section shape differs from the screened approximation")
    return new,point,error


def recheck(source,design,index,out):
    if out.exists():
        raise ValueError("Use a fresh output folder")
    raw = design.read_bytes()
    report = json.loads(raw)
    data,point,delta = rebuild(json.loads(source.read_text(encoding="utf-8-sig")),report,index)
    out.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp)/"check"
        root.mkdir()
        (root/"blade.katana").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        cad = root/"rotor"
        case = export(data,cad,cad=True,cells=point["cells_per_radius"])
        result = Run(replace(case,wake_enabled=False)).solve()
        loads = stats(result,case,report["plan"])
        _,_,limits = margins(loads,point["required_N"],report["plan"])
        if limits:
            raise ValueError("Rebuilt rotor exceeds limits. "+", ".join(limits))
        if loads["status"]!="eligible":
            raise ValueError("Rebuilt rotor needs review. "+loads["reason"])
        native = _rings(case,assembly(case,cad/"cad")[0])
        properties,failures = assessor(case,native,report["design_space"]["beam"])(case,result)
        if failures:
            raise ValueError("Rebuilt blade exceeds limits. "+", ".join(failures))
        fields = {key:loads[key] for key in ("thrust_N","power_W","torque_Nm","tip_mach")}
        fields.update(properties)
        differences = {k:fields[k]-point[k] for k in fields}
        if not all(np.isclose(v,point[k],rtol=1e-5,atol=1e-9) for k,v in fields.items()):
            raise ValueError("Rebuilt loads or structure differ from the selected study")
        audit = dict(schema="vortex.rebuild/1",design_sha256=hashlib.sha256(raw).hexdigest(),
                     design=report["best"],condition=index,centered_profile_error_m=delta,
                     values=fields,differences=differences,warnings=loads["warnings"],
                     scope="Reproduction of one operating point. Independently mesh and check the new STEP.")
        (root/"check.json").write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        run = root/"run"
        run.mkdir()
        for name,body in records(result).items():
            (run/name).write_text(body,encoding="utf-8",newline="\n")
        root.rename(out)
    return audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project",type=Path)
    p.add_argument("design",type=Path)
    p.add_argument("--condition",type=int,required=True)
    p.add_argument("--katana-root",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.katana_root:
            use_checkout(args.katana_root)
        print(json.dumps(recheck(args.project,args.design,args.condition,args.out.resolve())["values"]))
    except (ValueError,ArithmeticError,KeyError,TypeError,IndexError,AttributeError,OSError,ImportError,RuntimeError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
