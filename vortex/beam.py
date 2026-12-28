"""Straight rotating cantilever with coupled transverse bending and centrifugal tension."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from .anvil import read_run, verify_export
from .case import number
from .output import csv_text
from .surface import assembly, analytic, rotate
from . import structure,layup


def properties(points):
    """Area, centered section and integral of [t,z] outer [t,z] over a solid polygon."""
    p = np.asarray(points, float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or not np.isfinite(p).all():
        raise ValueError("Expected finite tangential and axial section coordinates")
    p = p - p.mean(axis=0)
    q = np.roll(p, -1, axis=0)
    cross = p[:,0]*q[:,1] - p[:,1]*q[:,0]
    area = cross.sum()/2
    if abs(area) < 1e-14:
        raise ValueError("Degenerate section")
    center = cross @ (p+q)/(6*area)
    # Each polygon edge spans an oriented triangle with the origin.
    moment = sum(a.T @ (cross[:,None]*a) for a in (p, q, p+q))/24
    inertia = np.sign(area)*(moment-area*np.outer(center,center))
    if np.linalg.eigvalsh(inertia).min() <= 0:
        raise ValueError("Section has nonpositive bending stiffness")
    return abs(area), p-center, inertia


def _basis(u, length):
    slope = np.array([6*u*(u-1)/length, 1-4*u+3*u*u, 6*u*(1-u)/length, 3*u*u-2*u])
    bend = np.array([(12*u-6)/length**2, (6*u-4)/length, (6-12*u)/length**2, (6*u-2)/length])
    return slope, bend


def _mesh(span, profiles, grip, loads, divisions):
    if (span.ndim != 1 or len(span) < 2 or profiles.ndim != 3
            or len(profiles) != len(span) or profiles.shape[-1] != 2
            or not np.isfinite(profiles).all()):
        raise ValueError("Each radial station needs a corresponding finite polygon")
    length = span[-1] - grip
    if (type(divisions) is not int or not 2 <= divisions <= 160 or length <= 0
            or np.any(np.diff(span) <= 0) or grip < span[0]-1e-10
            or not np.isfinite(span).all() or not np.isfinite(loads).all()
            or np.any(loads[:,0] < grip) or np.any(loads[:,0] > span[-1]+1e-10)):
        raise ValueError("Check ordered stations, clamp, force radii and 2–160 beam divisions")
    # Exact load locations first. Merge near-coincident profile stations to avoid slivers.
    fixed = sorted(set([grip, span[-1], *np.clip(loads[:,0], grip, span[-1])]))
    if np.min(np.diff(fixed)) < length*1e-5:
        raise ValueError("A strip is too close to another load or end constraint")
    for x in span:
        if grip < x < span[-1] and min(abs(x-y) for y in fixed) > length*1e-3:
            fixed.append(x)
    fixed.sort()
    radii = [grip]
    for left, right in zip(fixed, fixed[1:]):
        count = max(1, round((right-left)/length*divisions))
        radii.extend(np.linspace(left, right, count+1)[1:])
    if len(radii) > 301:
        raise ValueError("Reduce beam divisions or the number of profile stations")
    x = np.array(radii)
    i = np.searchsorted(span, x).clip(1, len(span)-1)
    t = ((x-span[i-1])/(span[i]-span[i-1]))[:,None,None]
    return x, (1-t)*profiles[i-1]+t*profiles[i]


def solve(span, profiles, grip, loads, young, density, omega, divisions=32, *, grip_stiffness=None,
          shells=None,contact=None):
    """Hermite beam elements. Each force row is radius, tangential force, axial force."""
    young, density = number(young, "Young modulus"), number(density, "density")
    grip, omega = number(grip, "clamp radius"), number(omega, "angular speed")
    if min(young, density) <= 0 or grip < 0:
        raise ValueError("Supply positive modulus and density and a nonnegative clamp radius")
    loads = np.asarray(loads, float)
    if loads.ndim != 2 or loads.shape[1] != 3 or not len(loads):
        raise ValueError("Expected at least one transverse point load")
    x, sections = _mesh(np.asarray(span, float), np.asarray(profiles, float), grip, loads, divisions)
    section = layup.section(young,density,shells)
    bed = layup.support(contact,x[-1]-grip)
    if bed and grip_stiffness is not None:
        raise ValueError("Choose distributed contact or a point grip")
    ndof = len(x)*4
    matrix = np.zeros((ndof, ndof))
    foundation = np.zeros_like(matrix) if bed else None
    rhs = np.zeros(ndof)
    for r, ft, fz in loads:
        j = int(np.argmin(abs(x-r)))*4
        rhs[j:j+2] += [ft, fz]
    tension = np.zeros(len(x))
    points, weights = np.polynomial.legendre.leggauss(5)
    mass = 0.
    # For a linearly lofted ring the area is quadratic in u. Integrate the
    # centrifugal force density exactly from the free tip to each quadrature point.
    for i in reversed(range(len(x)-1)):
        length = x[i+1]-x[i]
        a, b = sections[i:i+2]
        a0, am, a1 = (properties(ring)[0] for ring in (a, (a+b)/2, b))
        area = np.array([a0, 4*am-3*a0-a1, 2*(a1+a0-2*am)])
        mass += section["density"]*length*(area @ [1., .5, 1/3])
        terms = section["density"]*omega**2*length*np.convolve(area, [x[i],length])/np.arange(1,5)
        tension[i] = tension[i+1]+terms.sum()
        local = matrix[4*i:4*i+8,4*i:4*i+8]
        for u, w in zip((points+1)/2, weights/2):
            _, _, inertia = properties((1-u)*a+u*b)
            slope, bend = _basis(u, length)
            axial = tension[i]-terms @ (u**np.arange(1,5))
            local += length*w*(section["EI_pa"]*np.kron(np.outer(bend,bend), inertia)
                               + axial*np.kron(np.outer(slope,slope), np.eye(2)))
        if bed and x[i]<grip+bed[0]:
            # Only integrate the part of this Hermite element inside the grip.
            overlap = min(length,grip+bed[0]-x[i])
            for u,w in zip((points+1)*overlap/(2*length),weights/2):
                shape = [1-3*u*u+2*u**3,length*u*(1-u)**2,3*u*u-2*u**3,length*u*u*(u-1)]
                foundation[4*i:4*i+8,4*i:4*i+8] += overlap*w*np.kron(np.outer(shape,shape),np.diag(bed[1:]))
    displacement = np.zeros(ndof)
    springs = structure.grip(grip_stiffness)
    start = 0 if bed else 2 if springs else 4
    if bed:
        matrix += foundation
    if springs:
        matrix[2:4,2:4] += np.diag(springs[::-1])
    displacement[start:] = np.linalg.solve(matrix[start:,start:], rhs[start:])
    residual = matrix @ displacement - rhs
    if (not np.isfinite(residual).all()
            or abs(residual[start:]).max() > 1e-5*max(1., abs(rhs).max())):
        raise ValueError("Poorly conditioned beam. Check section thickness and station spacing")
    if springs:
        residual[2:4] -= displacement[2:4]*springs[::-1]
    if bed:
        # Condense the distributed forces and nodal couples to the grip origin.
        support = -(foundation@displacement).reshape(-1,4)
        residual[:2] = support[:,:2].sum(axis=0)
        residual[2:4] = support[:,2:4].sum(axis=0)+(x-grip)@support[:,:2]
    rows = []
    state = displacement.reshape(-1,4)
    for i, r in enumerate(x):
        area, yz, _ = properties(sections[i])
        j = min(i, len(x)-2)
        bend = _basis(float(i-j), x[j+1]-x[j])[1]
        curvature = bend @ state[j:j+2].reshape(4,2)
        uniform = tension[i]/(area*section["EA_pa"])
        bending = yz @ curvature
        stress = np.array([modulus*(uniform-scale*bending) for scale,modulus in section["bands"]])
        rows.append(dict(radius_m=float(r), area_m2=float(area), tension_N=float(tension[i]),
                         tangent_m=float(state[i,0]), axial_m=float(state[i,1]),
                         tangent_slope=float(state[i,2]), axial_slope=float(state[i,3]),
                         min_normal_Pa=float(stress.min()), max_normal_Pa=float(stress.max())))
    ratio = float(np.linalg.norm(state[:,:2], axis=1).max()/(x[-1]-grip))
    slope_max = float(np.linalg.norm(state[:,2:], axis=1).max())
    warnings = []
    if ratio > .05 or slope_max > .1:
        warnings.append("Small deflection or slope threshold exceeded. Use a nonlinear analysis.")
    return dict(schema="vortex.beam/1", young_pa=young, density_kg_m3=density, omega_rad_s=omega,
                elements=len(x)-1, grip_m=grip, grip_Nm_rad=springs,shells=shells,contact=contact,
                axial_modulus_pa=section["EA_pa"],bending_modulus_pa=section["EI_pa"],
                effective_density_kg_m3=section["density"],
                support_energy_J=float(.5*displacement@foundation@displacement) if bed else
                    float(.5*np.dot(displacement[2:4]**2,springs[::-1])) if springs else 0.,
                modeled_mass_kg=float(mass), root_tension_N=float(tension[0]),
                reaction_tangent_N=float(residual[0]), reaction_axial_N=float(residual[1]),
                reaction_flap_Nm=float(-residual[3]), reaction_edge_Nm=float(residual[2]),
                bending_potential_J=float(.5*(displacement @ rhs)), peak_slope=slope_max,
                max_deflection_fraction=ratio, stations=rows, warnings=warnings)


def analyze(run, *, katana=None, rectangle=None, stage=1, blade=1, grip_m=None,
            young_pa, density, divisions=32, preload_rpm=None, grip=None,shells=None,contact=None):
    rotor, _, strips, meta = read_run(run, stage, blade)
    stiffness = grip
    grip = rotor.root*rotor.radius_m if grip_m is None else number(grip_m, "clamp radius")
    if grip > rotor.root*rotor.radius_m+1e-10:
        raise ValueError("The clamp cannot exclude an active strip")
    bed = layup.support(contact,rotor.radius_m-grip)
    if bed and grip+bed[0]>rotor.root*rotor.radius_m+1e-10:
        raise ValueError("Distributed contact must stay inside the inactive root")
    if katana and rectangle is not None:
        raise ValueError("Choose only one beam section source")
    receipt = None
    if rectangle is not None:
        width, height = [number(v,"section dimension") for v in rectangle]
        if min(width,height) <= 0:
            raise ValueError("Use positive rectangle width and height")
        corners = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*[width/2,height/2]
        span, profiles = [grip, rotor.radius_m], [corners, corners]
        source = "Uniform rectangular approximation"
    else:
        if katana:
            receipt = verify_export(katana, rotor)
            blades, source = assembly(rotor, katana/"cad"), "KATANA solid section polygons"
        else:
            if any(n.startswith("Initial CAD pose ") for n in rotor.source_notes):
                raise ValueError("Provide --katana for a KATANA project or specify a rectangular approximation")
            blades, source = analytic(rotor), "Assumed solid NACA 0012 polygons"
        angle = math.radians(rotor.phase_deg+360*(blade-1)/rotor.blade_count)
        rings = rotate(blades[blade-1], -angle)
        if np.ptp(rings[:,:,0],axis=1).max() > 1e-7:
            raise ValueError("Use radial section planes for this straight beam approximation")
        span, profiles = rings[:,:,0].mean(axis=1), rings[:,:,1:]
        if abs(span[-1]-rotor.radius_m) > 1e-7:
            raise ValueError("Section tip does not match the aerodynamic radius")
        span[-1] = rotor.radius_m
    loads = [(row["r_m"], row["tangent_N_m"]*row["dr_m"], row["axial_N_m"]*row["dr_m"])
             for row in strips]
    rpm = rotor.rpm if preload_rpm is None else number(preload_rpm, "preload rpm")
    if not 0 <= rpm <= 100000:
        raise ValueError("Invalid centrifugal preload speed")
    report = solve(span, profiles, grip, loads, young_pa, density, rpm*math.pi/30, divisions,
                   grip_stiffness=stiffness,shells=shells,contact=contact)
    report.update(aero_rpm=rotor.rpm, preload_rpm=rpm)
    if rpm != rotor.rpm:
        report["warnings"].append("Aerodynamic strip loads held fixed as centrifugal preload changes.")
    report.update(stage=stage, blade=blade, section_model=source, katana=receipt,
                  inputs_sha256=meta["inputs_sha256"], rotor=rotor.name,
                  scope="Linear straight beam, steady aerodynamic loads and centrifugal tension. Review support and material inputs.")
    report["warnings"].extend(meta["warnings"])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--young-pa", type=float, required=True)
    parser.add_argument("--density", type=float, required=True, help="core or homogeneous density in kg/m3")
    parser.add_argument("--layup",type=Path,help="reinforcement shells and optional contact JSON")
    parser.add_argument("--grip-m", type=float, help="clamp radius, default active root")
    parser.add_argument("--grip",type=float,nargs=2,metavar=("FLAP","EDGE"),help="N m/rad")
    parser.add_argument("--katana", type=Path, help="matching CAD export directory")
    parser.add_argument("--rectangle", type=float, nargs=2, help="tangential width and axial height in m")
    parser.add_argument("--stage", type=int, default=1)
    parser.add_argument("--blade", type=int, default=1)
    parser.add_argument("--divisions", type=int, default=32)
    parser.add_argument("--out", type=Path, required=True)
    args = vars(parser.parse_args())
    out = args.pop("out")
    try:
        path = args.pop("layup")
        if path:
            data = json.loads(path.read_text(encoding="utf-8-sig"))
            if not isinstance(data,dict) or not data or set(data)-{"shells","contact"}:
                raise ValueError("Specify shells or contact in the layup file")
            args.update(data)
        report = analyze(**args)
        out.mkdir(parents=True)
        (out/"beam.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        (out/"stations.csv").write_text(csv_text(report["stations"]), encoding="utf-8", newline="")
        print(report["section_model"], report["elements"], "elements. Tip", report["stations"][-1])
        for warning in report["warnings"]:
            print(warning)
    except (ArithmeticError, OSError, ValueError, KeyError, TypeError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
