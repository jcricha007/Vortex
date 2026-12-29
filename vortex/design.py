"""Compare rotor geometries with scheduled controls and rotating beam constraints."""
import argparse
from dataclasses import replace
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")

import numpy as np

from .anvil import verify_export
from .beam import solve
from .case import Case,number
from .loads import blade_loads
from .optimize import GEOMETRY,candidate
from .schedule import schedule,table,validate
from .structure import grip
from .surface import analytic,assembly,rotate

CAPS = {"max_blade_mass_kg":"blade_mass_kg","max_deflection_m":"deflection_m",
        "max_normal_pa":"peak_normal_pa","max_grip_moment_nm":"grip_moment_nm",
        "max_root_tension_N":"root_tension_N"}


def _settings(spec):
    if (not isinstance(spec,dict) or set(spec)-{"young_pa","density_kg_m3","grip_Nm_rad",
            "divisions","grip_m","shells","contact",*CAPS} or not set(spec)&CAPS.keys()):
        raise ValueError("Supply a beam material and at least one structural limit")
    for key in ("young_pa","density_kg_m3",*(k for k in CAPS if k in spec)):
        if number(spec.get(key),key)<=0:
            raise ValueError("Use positive stiffness, density and structural limits")
    grip(spec.get("grip_Nm_rad"))
    divisions = spec.get("divisions",32)
    if type(divisions)!=int or not 2<=divisions<=160:
        raise ValueError("Choose two to 160 beam divisions")


def _rings(case,blade):
    rings = rotate(blade,-math.radians(case.phase_deg))
    if np.ptp(rings[:,:,0],axis=1).max()>1.e-7:
        raise ValueError("The straight beam requires radial planes")
    span = rings[:,:,0].mean(axis=1)
    if abs(span[-1]-case.radius_m)>1.e-7:
        raise ValueError("The section tip must match the rotor radius")
    span[-1] = case.radius_m
    return span,rings[:,:,1:]


def _posed(base,design,native):
    """Scale each original section and rotate its local axes through the pitch change."""
    if native is None:
        return _rings(design,analytic(design)[0])
    span,profiles = native
    def sample(c):
        r,chord,angle = np.asarray(c.sections).T
        return np.interp(span/c.radius_m,r,chord),np.interp(span/c.radius_m,r,angle)+c.collective_deg
    c0,a0 = sample(base)
    c1,a1 = sample(design)
    delta = np.deg2rad(-design.rotation*(a1-a0))
    x,y = np.cos(delta),np.sin(delta)
    rotation = np.stack([x,y,-y,x],axis=1).reshape(-1,2,2)
    return span,(profiles@rotation)*(c1/c0)[:,None,None]


def assessor(base,native,spec):
    _settings(spec)
    support = number(spec.get("grip_m",base.root*base.radius_m),"Support position")
    first = base.root*base.radius_m if native is None else native[0][0]
    if not max(0.,first-1e-10)<=support<=base.root*base.radius_m+1e-10:
        raise ValueError("Support must lie between the first section and the active root")
    from . import layup
    layup.section(spec["young_pa"],spec["density_kg_m3"],spec.get("shells"))
    bed = layup.support(spec.get("contact"),base.radius_m-support)
    if bed and (spec.get("grip_Nm_rad") is not None or support+bed[0]>base.root*base.radius_m+1e-10):
        raise ValueError("Keep distributed grip within the inactive root and remove point springs")

    def inspect(design,result):
        span,rings = _posed(base,design,native)
        if "elastic" in result:
            info = result["elastic"]
            r = np.r_[design.root,info["r_over_R"]]
            angle = np.interp(span/design.radius_m,r,np.r_[0.,info["twist_deg"]])
            delta = np.deg2rad(-design.rotation*angle)
            x,y = np.cos(delta),np.sin(delta)
            rings = rings@np.stack([x,y,-y,x],axis=1).reshape(-1,2,2)
        _,strips,_ = blade_loads(result)
        loads = [(r["r_m"],r["dr_m"]*r["tangent_N_m"],r["dr_m"]*r["axial_N_m"])
                 for r in strips if r["blade"]==1]
        try:
            response = solve(span,rings,support,loads,spec["young_pa"],spec["density_kg_m3"],
                             design.omega,spec.get("divisions",32),grip_stiffness=spec.get("grip_Nm_rad"),
                             shells=spec.get("shells"),contact=spec.get("contact"))
        except np.linalg.LinAlgError as exc:
            raise ValueError("Beam stiffness solve failed") from exc
        stations = response["stations"]
        values = dict(blade_mass_kg=response["modeled_mass_kg"],
                      root_tension_N=response["root_tension_N"],
                      grip_moment_nm=math.hypot(response["reaction_flap_Nm"],response["reaction_edge_Nm"]),
                      deflection_m=max(math.hypot(s["axial_m"],s["tangent_m"]) for s in stations),
                      peak_normal_pa=max(max(abs(s["max_normal_Pa"]),abs(s["min_normal_Pa"])) for s in stations),
                      tip_axial_m=stations[-1]["axial_m"],tip_tangent_m=stations[-1]["tangent_m"])
        failures = [k for k,field in CAPS.items() if k in spec and values[field]>spec[k]]
        failures.extend(response["warnings"])
        return values,failures
    return inspect


def section_choices(case,models):
    if not isinstance(models,dict) or len(models)>12:
        raise ValueError("Supply up to twelve named section models")
    options = {"baseline":case}
    for name,data in models.items():
        if (not isinstance(name,str) or not name.isidentifier() or len(name)>32 or name=="baseline"
                or not isinstance(data,dict) or len(data)!=2 or "source" not in data
                or not isinstance(data["source"],str) or not 1<=len(data["source"].strip())<=250):
            raise ValueError("Name each airfoil and supply its source and one aerodynamic model")
        key = next(k for k in data if k!="source")
        if key not in {"polar","polar_grid","zero_lift_deg"} or not data[key]:
            raise ValueError("Choose a polar, polar_grid or zero_lift_deg curve for each airfoil")
        model = dict(polar=None,polar_grid=None,zero_lift_deg=None)
        model[key] = data[key]
        options[name] = replace(case,**model,source_notes=[*case.source_notes,
                               f"Section override {name} | {data['source']}"])
    return options


def rotor_mass(row):
    return row["blade_mass_kg"]*row.get("blade_count",1)


def rank(rows):
    feasible = [r for r in rows if r["status"]=="selected"]
    for r in rows:
        r["pareto"] = r["status"]=="selected" and not any(
            s["upper_Wh"]<=r["upper_Wh"] and rotor_mass(s)<=rotor_mass(r)
            and (s["upper_Wh"]<r["upper_Wh"] or rotor_mass(s)<rotor_mass(r))
            for s in feasible)
    return min(feasible,key=lambda r:(r["upper_Wh"],rotor_mass(r),r["design"])) if feasible else None


def study(case,plan,spec,katana=None,emit=None):
    validate(case,plan)
    if not isinstance(spec,dict) or set(spec)-{"beam","variants","elastic","airfoils","max_rotor_mass_kg"} or not {"beam","variants"}<=spec.keys():
        raise ValueError("Provide beam settings and geometry variants")
    if "elastic" in spec:
        from .elastic import validate as check
        check(spec["elastic"])
    variants = spec["variants"]
    if (not isinstance(variants,list) or not 1<=len(variants)<=23
            or (1+len(variants))*len(plan["rpms"])*len(plan["conditions"])>192):
        raise ValueError("Choose 1–23 variants and at most 192 search trims with baseline")
    receipt,native = None,None
    if katana:
        receipt = verify_export(katana,case)
        native = _rings(case,assembly(case,katana/"cad")[0])
    elif any(n.startswith("Initial CAD pose ") for n in case.source_notes):
        raise ValueError("Supply the original KATANA directory for a native blade")
    inspect = assessor(case,native,spec["beam"])
    options = section_choices(case,spec.get("airfoils",{}))
    mass_limit = number(spec.get("max_rotor_mass_kg",1e30),"Blade set mass limit")
    if mass_limit<=0:
        raise ValueError("Blade set mass limit must be positive")
    designs = [dict(GEOMETRY,blade_count=case.blade_count,airfoil="baseline")]
    for values in variants:
        if not isinstance(values,dict) or set(values)-designs[0].keys():
            raise ValueError("Choose chord, twist, blade count or a named airfoil")
        choice = {**designs[0],**values}
        if type(choice["blade_count"])!=int or not 1<=choice["blade_count"]<=12:
            raise ValueError("Use one to twelve blades")
        if not isinstance(choice["airfoil"],str) or choice["airfoil"] not in options:
            raise ValueError("Unknown airfoil choice")
        if native is not None and (choice["blade_count"]!=case.blade_count or choice["airfoil"]!="baseline"):
            raise ValueError("Rebuild changed blade counts or profiles in KATANA first")
        for k in GEOMETRY:
            if number(choice[k],k)<=0 and k.endswith("_scale"):
                raise ValueError("Chord scales must be positive")
        if choice in designs:
            raise ValueError("Duplicate geometry including the baseline")
        designs.append(choice)
    rows,studies = [],[]
    for i,values in enumerate(designs,1):
        row = dict(design=i,**values,rotor_mass_kg=None,status="failed",reason="",upper_Wh=None,energy_Wh=None,
                   **dict.fromkeys(CAPS.values()))
        def progress(**event):
            if emit:
                emit(design=i,**event)
        try:
            design = replace(candidate(options[values["airfoil"]],values),blade_count=values["blade_count"])
            if i>1 and native is not None:
                notes = [n for n in case.source_notes if not n.startswith(("Initial CAD pose ","KATANA "))]
                design = replace(design,source_notes=[*notes,"Screening variant. Regenerate the KATANA geometry before export."])
            def check_structure(c,result):
                data,failures = inspect(c,result)
                data["rotor_mass_kg"] = data["blade_mass_kg"]*c.blade_count
                if data["rotor_mass_kg"]>mass_limit:
                    failures.append("max_rotor_mass_kg")
                return data,failures
            r = schedule(design,plan,progress,check_structure,spec.get("elastic"))
            row.update(status=r["status"],reason=r["reason"],upper_Wh=r["upper_Wh"],energy_Wh=r["energy_Wh"])
            if r["selected"]:
                if r["elastic"]:
                    row["peak_twist_deg"] = max(p["peak_twist_deg"] for p in r["selected"])
                for field in CAPS.values():
                    row[field] = max(p[field] for p in r["selected"])
                row["rotor_mass_kg"] = rotor_mass(row)
            studies.append(r)
        except (ValueError,ArithmeticError) as exc:
            row["reason"] = str(exc)
            studies.append(None)
        rows.append(row)
    best = rank(rows)
    return dict(schema="vortex.design/1",baseline=case.data(),plan=plan,design_space=spec,
                geometry_hash=receipt["geometry_hash"] if receipt else None,
                section_model="Transformed KATANA polygons" if native else "Assumed solid NACA 0012 for structure, including aerodynamic overrides",
                rows=rows,studies=studies,best=best["design"] if best else None,
                scope=("Steady torsional feedback. " if spec.get("elastic") else "Steady one-way loads. ")+
                      "Linear bending and centrifugal tension. Rebuild altered CAD and check section data before use.")


def points(report):
    return [dict(design=i,**point) for i,s in enumerate(report["studies"],1) if s
            for point in s["rows"]+s["verification"]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("case","plan","designs"):
        p.add_argument(key,type=Path)
    p.add_argument("--katana",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Use a new output directory")
        def progress(**e):
            if e["iteration"]==1 and not e["step"]:
                print("Design",e["design"],"check" if e["verification"] else "search",
                      e["condition"],e["rpm"],"rpm",flush=True)
        r = study(Case.read(args.case),json.loads(args.plan.read_text(encoding="utf-8-sig")),
                  json.loads(args.designs.read_text(encoding="utf-8-sig")),args.katana,progress)
        args.out.mkdir(parents=True)
        (args.out/"design.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        (args.out/"designs.csv").write_text(table(r["rows"]),encoding="utf-8",newline="")
        trials = points(r)
        if trials:
            (args.out/"points.csv").write_text(table(trials),encoding="utf-8",newline="")
        if r["best"]:
            winner = r["studies"][r["best"]-1]
            (args.out/"controls.csv").write_text(table(winner["selected"]),encoding="utf-8",newline="")
        print("Selected design",r["best"])
    except (OSError,ValueError,TypeError,KeyError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
