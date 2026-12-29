"""Transfer a converged Vortex blade load to an ANVIL solid model."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .case import Case
from .loads import blade_loads
from .output import csv_text
from .transfer import balance, distribute, in_frame


def _json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def read_run(run, stage=1, blade=None):
    """Rebuild integrated loads from the solved rings and verify the published strips."""
    case = Case.read(run / "case.json")
    result = _json(run / "summary.json")
    stages = case.stages()
    if not 1 <= stage <= len(stages) or len(stages) != len(result["stages"]):
        raise ValueError("Stage selection or run summary does not match the case")
    if result["summary"]["converged"] is not True:
        raise ValueError("ANVIL transfer requires a converged steady run")
    for i, ((rotor, offset), solved) in enumerate(zip(stages, result["stages"], strict=True), 1):
        expected = dict(origin_m=[0, 0, offset * case.radius_m], axis=[0, 0, rotor.rotation],
                        rpm=rotor.rpm, root=rotor.root, blade_count=rotor.blade_count,
                        phase_deg=rotor.phase_deg)
        if (solved["summary"]["converged"] is not True
                or any(solved[k] != v for k, v in expected.items())):
            raise ValueError(f"Stage {i} is unconverged or differs from the case")
        path = run / ("rings.csv" if i == 1 else f"rings-{i}.csv")
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream, strict=True))
        rings = {k: [float(r[k]) for r in rows]
                 for k in ("r_over_R", "dr_m", "dT_N", "dQ_Nm", "chord_m", "pitch_deg")}
        span, chord, twist = np.asarray(rotor.sections).T
        radius = rings["r_over_R"]
        if (not rows or not np.isfinite(list(rings.values())).all()
                or not np.allclose(rings["chord_m"], np.interp(radius, span, chord), rtol=1e-10, atol=1e-12)
                or not np.allclose(rings["pitch_deg"], np.interp(radius, span, twist) + rotor.collective_deg,
                                   rtol=1e-10, atol=1e-10)):
            raise ValueError(f"Stage {i} has invalid ring data or changed chord or pitch")
        solved["rings"] = rings
    report, strips, _ = blade_loads(dict(result, case=case.data()))
    if csv_text(strips) != (run / "blade-strips.csv").read_text(encoding="utf-8-sig"):
        raise ValueError("Blade strips differ from the solved rings. Export the run again.")
    published = _json(run / "blade-loads.json")
    names = ["case.json", "summary.json", "rings.csv"]
    if len(stages) == 2:
        names.append("rings-2.csv")
    digests = {name: _digest((run / name).read_text(encoding="utf-8-sig").encode()) for name in names}
    if "inputs_sha256" not in published and result.get("version") == "0.5.2":
        report["warnings"].append("Legacy 0.5.2 run has no input digests. Check the original case.")
    elif published.get("inputs_sha256") != digests:
        raise ValueError("The solved case, summary or ring files have changed since export")
    report["inputs_sha256"] = digests
    selected = [r for r in strips if r["stage"] == stage and (blade is None or r["blade"] == blade)]
    if not selected:
        raise ValueError("Choose an existing blade, numbered from 1")
    return stages[stage-1][0], result["stages"][stage-1]["origin_m"], selected, report


def verify_cad(folder, rotor, provenance):
    """Require the same KATANA export, SI scale, aerodynamic projection and CAD pose."""
    receipt = verify_export(folder, rotor)
    step = receipt["step_sha256"]
    if (provenance.get("step_sha256") != step or provenance.get("cad_sha256", step) != step
            or provenance.get("geometry", {}).get("step_units") != "mm"):
        raise ValueError("Mesh and KATANA export must use the same millimetre STEP file")
    return receipt


def verify_export(folder, rotor):
    """Validate the KATANA source and pose independently of a downstream solid mesh."""
    receipt = _json(folder / "katana.json")
    manifest = _json(folder / "cad" / "manifest.json")
    original = Case.read(folder / "case.json")
    step = _digest((folder / "cad" / "geometry.step").read_bytes())
    if (receipt["schema"] != "vortex.katana/1" or receipt["step_sha256"] != step
            or manifest["type"] != "katana.cad-handoff" or manifest["units"] != "mm"
            or manifest["files"]["geometry.step"]["sha256"] != step):
        raise ValueError("KATANA export must match the original millimetre STEP file")
    keys = ("sections", "radius_m", "root_cutout", "blade_count", "collective_deg", "rotation", "phase_deg")
    assembly = manifest["assembly"]
    if (any(getattr(rotor, k) != getattr(original, k) for k in keys)
            or assembly["blade_count"] != rotor.blade_count or assembly["azimuth_deg"] != rotor.phase_deg
            or any(assembly[k] != receipt[k] for k in ("root_offset_mm", "precone_deg"))
            or manifest["collective_deg"] != rotor.collective_deg
            or any(receipt[k] != manifest[k] for k in ("geometry_hash", "cad_pose_hash"))
            or f"Initial CAD pose {receipt['cad_pose_hash']}" not in rotor.source_notes
            or not any(n.startswith("KATANA ") and n.endswith(" geometry " + receipt["geometry_hash"])
                       for n in rotor.source_notes)):
        raise ValueError("Solved rotor and KATANA geometry or pose differ. Export the solved pose again.")
    return receipt


def _model(data, template, support, young_pa, poisson):
    from anvil.models import Material
    from anvil.solids import SolidCase, SolidMesh, SolidSupport

    if template:
        if any(x is not None for x in (support, young_pa, poisson)):
            raise ValueError("A template already supplies the supports and material")
        base = SolidCase.model_validate_json(data)
        if base.forces or base.surface_loads:
            raise ValueError("Start from an unloaded ANVIL template to avoid duplicate loads")
        return base.mesh, base.supports, base.material
    if not support or young_pa is None or poisson is None:
        raise ValueError("Specify --support, --young-pa and --poisson for a new solid case")
    mesh = SolidMesh.model_validate_json(data)
    if support not in mesh.face_regions:
        raise ValueError(f"Unknown support region {support}")
    supports = [SolidSupport(node=node) for node in sorted(set(mesh.region_nodes(support)))]
    material = Material(name="User-specified isotropic solid", young_modulus_pa=young_pa, poisson_ratio=poisson)
    return mesh, supports, material


def quarter_chord(katana,rotor,rows):
    """Interpolate the posed quarter chord, preserving each projected lever arm."""
    from .surface import assembly
    sections = _json(katana/"cad"/"manifest.json")["sections"]
    curves = []
    radial = np.asarray(rotor.sections)[:,0]*rotor.radius_m
    for blade,points in enumerate(assembly(rotor,katana/"cad")):
        q = np.asarray([.75*p[s["leading_edge_index"]]+.125*(
                         p[s["trailing_edge_upper_index"]]+p[s["trailing_edge_lower_index"]])
                         for p,s in zip(points,sections,strict=True)])
        angle = np.deg2rad(rotor.phase_deg)+2*np.pi*blade/rotor.blade_count
        if not np.allclose(q @ [np.cos(angle),np.sin(angle),0.],radial,rtol=0.,atol=1.e-9):
            raise ValueError("Posed quarter chord differs from the projected station radii")
        curves.append(q[:,[1,0,2]]*[-1,1,-1])
    return np.asarray([[np.interp(r["r_m"],radial,x) for x in curves[r["blade"]-1].T] for r in rows])


def export(run, out, *, mesh=None, template=None, katana=None, vortex_frame=False, posed=False,
           stage=1, blade=None, region="all", max_distance, support=None, young_pa=None, poisson=None,
           body_density=None, blade_mass_kg=None, angular_accel=0., gravity=(0., 0., 0.), acceleration=(0., 0., 0.)):
    """Write only after ANVIL has accepted and independently reloaded the new solid case."""
    if out.exists():
        raise ValueError("Choose an unused output directory")
    if (mesh is None) == (template is None) or bool(katana) == vortex_frame:
        raise ValueError("Select one structural input and one coordinate frame")
    rotor, origin, rows, report = read_run(run, stage, blade)
    if (run.parent/"map.json").is_file() and run.name.startswith("point-"):
        from .map_source import eligible as check_map_source
        check_map_source(run,rotor)
    inertial = body_density is not None or blade_mass_kg is not None
    if not inertial and (angular_accel or any(gravity) or any(acceleration)):
        raise ValueError("Provide --body-density or --blade-mass-kg for gravity or inertial loading")
    if blade_mass_kg is not None and blade is None and rotor.blade_count>1:
        raise ValueError("Select one blade mesh when specifying a per-blade mass")
    try:
        import anvil
        from anvil.solids import SolidCase, SolidForce, applied_forces
        data = (mesh or template).read_bytes()
        model, supports, material = _model(data, template, support, young_pa, poisson)
    except ImportError as exc:
        raise ValueError("Run with the ANVIL structural application Python environment") from exc

    receipt = verify_cad(katana, rotor, model.provenance) if katana else None
    if (receipt and blade is None and rotor.blade_count > 1
            and model.provenance.get("cad_inspection", {}).get("body_count", 1) > 1):
        raise ValueError("Select --blade for the single body meshed from a multi-body STEP")
    if not katana and any(n.startswith("Initial CAD pose ") for n in rotor.source_notes):
        raise ValueError("Use --katana and the matching export for a KATANA rotor")
    if region != "all" and region not in model.face_regions:
        raise ValueError(f"Unknown load region {region}")
    regions = model.face_regions if region == "all" else [region]
    fixed = {s.node for s in supports}
    eligible = set().union(*(model.region_nodes(name) for name in regions)) - fixed
    nodes = np.asarray(model.nodes)
    points, forces = in_frame(rows, origin, bool(katana))
    placement = None
    if posed:
        if not katana:
            raise ValueError("Posed strip placement requires KATANA")
        placed = quarter_chord(katana,rotor,rows)
        added = np.cross(placed-points,forces).sum(axis=0)
        if abs(added[2])>1.e-9*max(1.,np.linalg.norm(forces,axis=1).sum()*rotor.radius_m):
            raise ValueError("Quarter-chord placement changed the shaft reaction")
        placement = dict(line="posed quarter chord",added_moment_Nm=added.tolist(),
                         maximum_shift_m=float(np.linalg.norm(placed-points,axis=1).max()),
                         strip_points_m=placed.tolist())
        points = placed
    nodal, patches = distribute(points, forces, nodes, eligible, max_distance)
    aero = balance(points, forces, nodes, nodal)
    aero_count = int(nodal.any(axis=1).sum())
    if any(i not in eligible for i in np.flatnonzero(nodal.any(axis=1))):
        raise ValueError("Aerodynamic force outside the selected free region")
    inertia = None
    if inertial:
        from .inertia import body_loads
        # The KATANA transform is a reflection. The axial spin pseudovector keeps its sign.
        body, inertia = body_loads(model, body_density, rotor.rotation*rotor.omega,
                                    [0., 0., 0.] if katana else origin, angular_accel=angular_accel,
                                    gravity=gravity, acceleration=acceleration,blade_mass_kg=blade_mass_kg)
        nodal += body
        inertia["supported_body_nodes"] = sum(bool(body[i].any()) for i in fixed)
    loaded = np.flatnonzero(nodal.any(axis=1))
    if not len(loaded):
        raise ValueError("The selected strips produce no nodal loading")
    case = SolidCase(name=f"Vortex steady rotor, stage {stage}, blade {blade or 'all'}",
                     mesh=model, material=material, supports=supports,
                     forces=[SolidForce(node=int(i), force_n=tuple(nodal[i])) for i in loaded])
    payload = case.model_dump_json().encode("utf-8")
    restored = SolidCase.model_validate_json(payload)
    applied = applied_forces(restored)
    if not np.array_equal(applied, nodal):
        raise ValueError("ANVIL readback changed the nodal loads")
    if inertia:
        expected = sum(np.array(part["source_force_N"] + part["source_moment_Nm"])
                       for part in (aero, inertia["balance"]))
        check = balance(nodes, nodal, np.asarray(restored.mesh.nodes), applied, expected=expected)
    else:
        check = balance(points, forces, np.asarray(restored.mesh.nodes), applied)
    for row, patch in zip(rows, patches, strict=True):
        patch.update(blade=row["blade"], r_m=row["r_m"])
    audit = dict(schema="vortex.anvil/1", anvil_version=anvil.__version__, stage=stage, blade=blade,
                 rotor=rotor.name, rpm=rotor.rpm, collective_deg=rotor.collective_deg,
                 frame="KATANA stage local (-y,x,-z)" if katana else "Vortex global XYZ",
                 moment_reference="target origin", source_origin_m=origin, units="SI", katana=receipt,
                 inputs_sha256=report["inputs_sha256"],
                 selected_strips_sha256=_digest(csv_text(rows).encode()),
                 structural_input_sha256=_digest(data), solid_case_sha256=_digest(payload),
                 element_type=model.element_type, elements=len(model.tetrahedra), nodes=len(nodes),
                 support_region=support, supported_nodes=len(fixed), material=material.model_dump(),
                 load_region=region, loaded_nodes=len(loaded), max_distance_m=max_distance,
                 patches=patches, balance=check, warnings=report["warnings"], omitted=report["omitted"],
                 scope="Steady air loads only. Review load path and restraints before structural analysis.")
    if placement:
        audit["placement"] = placement
        audit["warnings"] = [*audit["warnings"],
            "Posed lever arms only. The aerodynamic solution uses the projected blade."]
    if inertia:
        audit.update(schema="vortex.anvil/2", body=inertia, aerodynamic_balance=aero,
                     aerodynamic_nodes=aero_count, scope="Steady air loads and rigid-body inertial snapshot.",
                     omitted=[v for v in report["omitted"] if v != "mass and inertia"] +
                             ["elastic motion", "gyroscopic precession", "stress stiffening"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        folder = Path(temp) / "transfer"
        folder.mkdir()
        (folder / "solid-case.json").write_bytes(payload)
        (folder / "transfer.json").write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        folder.rename(out)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="converged Vortex run directory")
    model = parser.add_mutually_exclusive_group(required=True)
    model.add_argument("--mesh", type=Path, help="ANVIL mesh.json")
    model.add_argument("--template", type=Path, help="unloaded ANVIL solid case with supports and material")
    frame = parser.add_mutually_exclusive_group(required=True)
    frame.add_argument("--katana", type=Path, help="vortex.katana --cad export directory")
    frame.add_argument("--vortex-frame", action="store_true", help="mesh is in global Vortex axes and metres")
    parser.add_argument("--stage", type=int, default=1)
    parser.add_argument("--posed",action="store_true",help="place projected loads on the posed KATANA quarter chord")
    parser.add_argument("--blade", type=int, help="1-based blade number, default all blades on the selected stage")
    parser.add_argument("--region", default="all", help="ANVIL load face group, default all named surfaces")
    parser.add_argument("--max-distance", type=float, required=True, help="surface search limit in metres")
    parser.add_argument("--support", help="face group to clamp on a new mesh")
    parser.add_argument("--young-pa", type=float, help="isotropic Young's modulus in Pa")
    parser.add_argument("--poisson", type=float, help="Poisson ratio")
    mass = parser.add_mutually_exclusive_group()
    mass.add_argument("--body-density", type=float, help="kg/m3 for the entire solid, enables centrifugal loads")
    mass.add_argument("--blade-mass-kg", type=float, help="mass of one blade distributed uniformly by volume")
    parser.add_argument("--angular-accel", type=float, default=0., help="rad/s2, positive for spin-up")
    parser.add_argument("--gravity", nargs=3, type=float, default=(0.,)*3, help="gravity XYZ in target axes, m/s2")
    parser.add_argument("--acceleration", nargs=3, type=float, default=(0.,)*3, help="hub acceleration XYZ, m/s2")
    parser.add_argument("--out", type=Path, required=True)
    try:
        audit = export(**vars(parser.parse_args()))
        print(audit["loaded_nodes"], "loaded nodes", json.dumps(audit["balance"]))
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError, RuntimeError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
