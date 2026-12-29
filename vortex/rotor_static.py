"""Fixed-root, small-displacement check on the complete exported ANVIL nodal forces."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .rotor_loading import wrench
from .solid import _geometry, _matrix, _strain


def internal_forces(case,u):
    """Evaluate elastic forces at quadrature points without a large rigid translation."""
    from anvil.solids import elasticity
    c = elasticity(case.material)
    internal = np.zeros_like(u)
    work = 0.
    for ids,g,w in _geometry(case.mesh):
        b = _strain(g)
        # Partition of unity makes this difference exact, even for curved elements.
        local = u[ids]-u[ids[:,:1]]
        strain = b @ local.reshape(len(ids),1,30,1)
        stress = c @ strain
        work += np.sum((strain*stress).sum(axis=(-2,-1))*w)
        forces = b.transpose(0,1,3,2) @ stress
        np.add.at(internal,ids,(forces[...,0]*w[...,None]).sum(axis=1).reshape(-1,10,3))
    return internal,float(work*.5)


def refined_solution(case,free,f):
    from scipy.sparse.linalg import splu
    matrix = _matrix(case,free.ravel())
    factor = splu(matrix,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.,
                  options={"SymmetricMode":True,"Equil":False})
    if (factor.U.diagonal()<=0).any() or not np.array_equal(factor.perm_r,factor.perm_c):
        raise ValueError("Unstable or poorly constrained solid")
    u = np.zeros_like(f)
    u[free] = factor.solve(f[free])
    scale = max(1.,np.linalg.norm(f[free]))
    original = float(np.linalg.norm(matrix@u[free]-f[free])/scale)
    del matrix
    for iteration in range(4):
        internal,energy = internal_forces(case,u)
        r = f[free]-internal[free]
        residual = float(np.linalg.norm(r)/scale)
        work = float(.5*np.sum(u*f))
        error = abs(energy-work)/max(1.e-12,abs(work))
        if iteration and residual<=1.e-5 and error<=1.e-6:
            return u,internal,dict(initial_residual=original,residual=residual,iterations=iteration,
                                    strain_energy_J=energy,half_work_J=work,relative_energy_error=error)
        if iteration<3:
            u[free] += factor.solve(r)
    raise ValueError(f"Solid equilibrium residual {residual:g} or energy error {error:g} exceeds tolerance")


def resultants(xyz, forces):
    return np.r_[forces.sum(axis=0), np.cross(xyz, forces).sum(axis=0)]


def equilibrium(case, region, expected):
    """Solve with the exported forces once, including loads directly on the clamp."""
    from anvil.solids import applied_forces
    fixed = sorted(set(case.mesh.region_nodes(region)))
    if (len(fixed)<3 or case.surface_loads or fixed!=sorted(s.node for s in case.supports)
            or any(set(s.dofs)!={1,2,3} for s in case.supports)):
        raise ValueError("Expected exactly one fully clamped root and nodal forces")
    xyz = np.asarray(case.mesh.nodes)
    free = np.ones_like(xyz,dtype=bool)
    free[fixed] = False
    f = applied_forces(case)
    load = resultants(xyz,f)
    if not np.allclose(load,expected,atol=1.e-9,rtol=1.e-9):
        raise ValueError("Case forces differ from transfer")
    u,internal,info = refined_solution(case,free,f)
    support = internal[fixed]-f[fixed]
    reactions = resultants(xyz[fixed],support)
    mismatch = load+reactions
    if (not np.isfinite(mismatch).all() or np.any(abs(mismatch)>1.e-6*np.maximum(1.,abs(load)))
            or info["strain_energy_J"]<0):
        raise ValueError("Root reactions or strain energy failed verification")
    peak = np.linalg.norm(u,axis=1)
    node = int(np.argmax(peak))
    return dict(free_dofs=int(free.sum()),**info,
                peak_node=node,max_displacement_m=float(peak[node]),displacement_m=u[node].tolist(),
                applied=load.tolist(),reactions=reactions.tolist(),force_error_N=float(max(abs(mismatch[:3]))),
                moment_error_Nm=float(max(abs(mismatch[3:])))),u,fixed,support


def read_blade(folder,rotor,b,*,aero_only=False):
    from anvil.solids import SolidCase
    i = b["blade"]
    path = folder/f"blade-{i}"
    audit = json.loads((path/"transfer.json").read_bytes())
    data = (path/"solid-case.json").read_bytes()
    if aero_only and (rotor["schema"]!="vortex.rotor-transfer/1"
                      or audit["katana"]["cad_pose_hash"]!=rotor["source"]["pose"]
                      or audit["rpm"]!=rotor["source"]["rpm"]):
        raise ValueError("Expected the posed aerodynamic transfer without inertia")
    if (audit["schema"]!=("vortex.anvil/1" if aero_only else "vortex.anvil/2")
            or audit["blade"]!=i or audit["support_region"]!=b["root"]
            or audit["solid_case_sha256"]!=b["case_sha256"] or hashlib.sha256(data).hexdigest()!=b["case_sha256"]
            or audit["structural_input_sha256"]!=b["mesh_sha256"] or audit["balance"]!=b["balance"]
            or audit["inputs_sha256"]["case.json"]!=rotor["source"]["case_sha256"]
            or audit["katana"]["step_sha256"]!=rotor["step_sha256"]):
        raise ValueError(f"Mismatched blade {i} transfer")
    case = SolidCase.model_validate_json(data)
    if (case.material.model_dump()!=audit["material"] or case.material.young_modulus_pa!=rotor["young_pa"]
            or case.material.poisson_ratio!=rotor["poisson"] or len(case.mesh.nodes)!=b["nodes"]
            or len(case.mesh.tetrahedra)!=b["elements"] or len(case.supports)!=b["fixed"]):
        raise ValueError("Solid does not match the rotor record")
    return case


def analyze(folder,out,*,fields=False,progress=None):
    if out.exists():
        raise ValueError("Choose a new output folder")
    raw = (folder/"rotor.json").read_bytes()
    rotor = json.loads(raw)
    if rotor["schema"]!="vortex.rotor-transfer/2":
        raise ValueError("Expected a combined rotor transfer")
    blades = rotor["blades"]
    count = len(blades)
    if (count<2 or [b["blade"] for b in blades]!=list(range(1,count+1))
            or len(rotor["loading"]["roots"])!=count or len({b["case_sha256"] for b in blades})!=count):
        raise ValueError("Incomplete rotor")
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)/"results"
        stage.mkdir()
        results = []
        for b,root in zip(blades,rotor["loading"]["roots"]):
            i = b["blade"]
            if progress:
                progress(f"Checking blade {i} of {count}")
            case = read_blade(folder,rotor,b)
            xyz = np.asarray(case.mesh.nodes)
            # Span measured normal to the verified planar root of each individual blade.
            origin = np.array(root["root_m"])
            radius = np.linalg.norm(origin)
            if root["blade"]!=i or not math.isfinite(radius) or radius<=0:
                raise ValueError("Invalid root location")
            radial = origin/radius
            spanwise = (xyz-origin)@radial
            span = float(max(spanwise))
            if span<=0 or max(abs(spanwise[s.node]) for s in case.supports)>1.e-6*(span+radius):
                raise ValueError("Clamp does not lie on the expected root plane")
            result,u,fixed,reactions = equilibrium(case,b["root"],wrench(b["balance"]))
            fraction = result["max_displacement_m"]/span
            result.update(blade=i,case_sha256=b["case_sha256"],span_m=span,peak_over_span=fraction,
                          review_large_motion=fraction>.05)
            if fields:
                name = f"blade-{i}.npz"
                np.savez_compressed(stage/name,displacement_m=u,root_node=fixed,reaction_N=reactions)
                result["field_sha256"] = hashlib.sha256((stage/name).read_bytes()).hexdigest()
            results.append(result)
            if progress:
                progress(f"Blade {i} residual {result['residual']:.3g}, peak/span {fraction:.2%}")
        total = np.sum([r["applied"] for r in results],axis=0)
        if not np.allclose(total,rotor["loading"]["applied"],rtol=1.e-9,atol=1.e-9):
            raise ValueError("Cases do not reproduce the shaft balance")
        record = dict(schema="vortex.rotor-static/1",rotor_sha256=hashlib.sha256(raw).hexdigest(),
                      blades=results,scope="Linear fixed-root screening with combined nodal loads. "
                      "No stress stiffening, large motion, hub flexibility or deformation feedback. "
                      "Review peak displacement above 5% of span. No design or strength qualification.")
        (stage/"static.json").write_text(json.dumps(record,indent=2,allow_nan=False),encoding="utf8")
        stage.rename(out)
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--fields",action="store_true",help="save displacements and root reactions in mesh order")
    args = p.parse_args()
    try:
        analyze(**vars(args),progress=lambda s:print(s,flush=True))
    except (ValueError,KeyError,RuntimeError,ImportError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
