"""Read a KATANA project through its installed model and geometry APIs."""
import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from .case import Case, number
from .geometry import prepare
from .surface import assembly


def use_checkout(path):
    """Only a trusted CLI argument can select an executable package directory."""
    root = Path(path).resolve(strict=True)
    if not (root/"katana_app"/"session.py").is_file():
        raise ValueError("Choose the checkout containing katana_app")
    sys.path.insert(0,str(root))


def projection(project, stations):
    if project.loop_spacing_mm:
        raise ValueError("Loop blades require a non-radial model. Choose a conventional KATANA blade.")
    projected = project.span_mm*math.cos(math.radians(project.precone_deg))
    offset = project.root_offset_mm
    radius = projected+offset
    def fraction(r):
        return (offset+projected*r)/radius
    rows = tuple((fraction(s.radius_fraction),s.chord_mm*.001,s.twist_deg) for s in stations)
    return radius*.001, max(.05,project.hub_radius_mm/radius,rows[0][0]), rows, fraction


def convert(record, collective=None, *, cells=12):
    try:
        from katana_app import __version__
        from katana_app.session import Document
        from katana_app.geometry import sample_sections, place_blade_point
        from katana_app.planform import effective_stations
        from katana_app.pose import cad_pose_hash
    except ImportError as exc:
        raise ValueError("Install KATANA or launch with --katana-root pointing to its trusted checkout") from exc
    if not isinstance(record,dict) or record.get("application")!="Katana" or record.get("units")!="mm":
        raise ValueError("Expected a millimetre KATANA project file")
    try:
        document = Document.from_dict(record)
        p, op = document.project, document.operating_point
        if collective is not None:
            op = replace(op,collective_deg=number(collective,"collective"))
        stations = effective_stations(p)
    except (KeyError,TypeError,AttributeError,IndexError) as exc:
        raise ValueError("Malformed KATANA project") from exc
    if len(stations)*p.blade_count>1600:
        raise ValueError("Reduce KATANA station count before generating a blade preview")
    radius,cutout,sections,fraction = projection(p,stations)
    geometry_hash = p.geometry_hash()
    pose_hash = cad_pose_hash(p,op)
    notes = [f"KATANA {__version__} geometry {geometry_hash}", f"Initial CAD pose {pose_hash}",
             "Projected radial blade model. Posed skin includes sweep and offsets. Hub and hardware omitted."]
    grid = None
    nu, sound = 1.5e-5, 340.8
    table = p.polar_data
    if table is not None:
        if table.geometry_hash!=geometry_hash:
            raise ValueError("KATANA polar belongs to a different geometry")
        grid = dict(source=("KATANA "+table.source+" "+table.source_sha256)[:300],
                    rows=[(fraction(r),*values) for r,*values in table.rows])
        nu,sound=table.kinematic_viscosity_m2_s,table.speed_of_sound_m_s
        notes.append("KATANA polar imported. Check validity and coverage before using its loads.")
    if any(s.twist_deg+op.collective_deg<0 for s in stations if fraction(s.radius_fraction)>=cutout):
        minimum=-min(s.twist_deg for s in stations if fraction(s.radius_fraction)>=cutout)
        raise ValueError(f"Negative section pitch. Supply a KATANA collective override of at least {minimum:g} degrees.")
    case = Case(schema="vortex.case/1",name=p.name,radius_m=radius,root_cutout=cutout,
                blade_count=p.blade_count,rotation=-1 if p.prop_hand=="left" else 1,
                phase_deg=p.azimuth_deg,rpm=op.rpm,collective_deg=op.collective_deg,
                axial_m_s=op.axial_velocity_m_s,density_kg_m3=op.density_kg_m3,
                sections=sections,polar_grid=grid,source_notes=notes,
                viscosity_m2_s=nu,speed_of_sound_m_s=sound,cells_per_radius=cells,max_steps=6500)
    # sample_sections without an operating point already includes station twist.
    # place_blade_point applies collective and assembly placement exactly once.
    local=sample_sections(p)
    if sum(map(len,local))*p.blade_count>400000:
        raise ValueError("KATANA section mesh exceeds the preview budget")
    rings = []
    for i in range(case.blade_count):
        xyz=np.array([[place_blade_point(p,q,i,op.collective_deg) for q in section] for section in local])
        rings.append(xyz[:,:,[1,0,2]]*[.001,-.001,-.001])
    receipt = dict(schema="vortex.katana/1",source_version=__version__,geometry_hash=geometry_hash,
                   cad_pose_hash=pose_hash,root_offset_mm=p.root_offset_mm,precone_deg=p.precone_deg,
                   frame="Vortex XYZ = KATANA (Y,-X,-Z), scaled mm to m",step_sha256=None)
    return case, rings, receipt, p, op


def preview(record, collective=None, current=None):
    case,rings,receipt,_,_=convert(record,collective)
    if current is not None:
        if (case.blade_count!=current.blade_count or case.rotation!=current.rotation or
                not np.allclose([case.radius_m,case.phase_deg],[current.radius_m,current.phase_deg],rtol=1e-11)
                or len(case.sections)!=len(current.sections)
                or not np.allclose(case.sections,current.sections,rtol=1e-11,atol=1e-12)):
            raise ValueError("Edited geometry differs from KATANA. Reimport or detach the CAD preview.")
        case=current
    report,sample,files=prepare(case,primary_rings=rings)
    files["katana.json"]=json.dumps(receipt,indent=2,allow_nan=False)+"\n"
    return case,report,sample,files


def export(record,out,collective=None,*,cad=False,cells=12):
    if out.exists():
        raise ValueError("Choose an unused output directory")
    case,rings,receipt,p,op=convert(record,collective,cells=cells)
    _,_,files=prepare(case,primary_rings=rings)
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        folder=Path(temp)/"export"
        folder.mkdir()
        if cad:
            from katana_app.cad_handoff import export_cad_handoff_bundle
            target=folder/"cad"
            export_cad_handoff_bundle(p,target,op)
            if not np.allclose(assembly(case,target),rings,rtol=1e-10,atol=1e-11):
                raise ValueError("Exported CAD rings do not reproduce the requested pose")
            receipt["step_sha256"]=hashlib.sha256((target/"geometry.step").read_bytes()).hexdigest()
        files["katana.json"]=json.dumps(receipt,indent=2,allow_nan=False)+"\n"
        for name,payload in files.items():
            (folder/name).write_bytes(payload if isinstance(payload,bytes) else payload.encode())
        folder.rename(out)
    return case


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("--katana-root",type=Path)
    parser.add_argument("--collective",type=float,help="explicit pitch override in degrees")
    parser.add_argument("--cells",type=int,default=12)
    parser.add_argument("--cad",action="store_true",help="also export checked STEP and BREP through KATANA")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    try:
        if args.katana_root:
            use_checkout(args.katana_root)
        record=json.loads(args.project.read_text(encoding="utf-8-sig"))
        case=export(record,args.out.resolve(),args.collective,cad=args.cad,cells=args.cells)
        print(case.name,case.blade_count,"blades",case.radius_m,"m radius",case.collective_deg,"deg")
    except (ValueError,ArithmeticError,OSError,ImportError,RuntimeError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
