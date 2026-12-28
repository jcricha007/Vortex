"""Compare a straight blade with an ANVIL quadratic solid under fixed strip loads."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")

import numpy as np

from .anvil import read_run, verify_export
from .beam import analyze
from .case import number
from .inertia import body_loads
from .output import csv_text
from .transfer import balance, in_frame
from . import structure


def _geometry(mesh):
    from anvil.solids import GAUSS, shape
    grad = np.array([shape(l)[1] for l in GAUSS])
    xyz = np.asarray(mesh.nodes)
    tet = np.array(mesh.tetrahedra, dtype=np.int32)
    for i in range(0, len(tet), 1024):
        ids = tet[i:i+1024]
        jac = xyz[ids].transpose(0,2,1)[:,None] @ grad
        det = np.linalg.det(jac)
        if not np.all(det>0):
            raise ValueError("Nonpositive solid Jacobian")
        yield ids, grad @ np.linalg.inv(jac), det/24


def _strain(g):
    # ANVIL engineering strain order xx, yy, zz, xy, yz, zx.
    b = np.zeros((*g.shape[:2],6,30))
    for i in range(3):
        b[:,:,i,i::3] = g[:,:,:,i]
        j = (i+1)%3
        b[:,:,3+i,i::3] = g[:,:,:,j]
        b[:,:,3+i,j::3] = g[:,:,:,i]
    return b


def _matrix(case, free, preload=None, stiffness=None):
    """Four-point C3D10 material matrix or initial-stress stiffness for unit preload."""
    from scipy.sparse import coo_matrix, eye, kron
    from anvil.solids import elasticity
    c = elasticity(case.material) if stiffness is None else stiffness
    geometric = preload is not None
    width = 10 if geometric else 30
    size = len(case.mesh.nodes)*(1 if geometric else 3)
    count = len(case.mesh.tetrahedra)
    values = np.empty((count,width,width))
    vertices = np.empty((count,width),dtype=np.int32)
    k = 0
    for ids, g, w in _geometry(case.mesh):
        b = _strain(g)
        sl = slice(k,k+len(ids))
        local_c = c[sl] if c.ndim==4 else c
        if geometric:
            u = preload[ids].reshape(len(ids),1,30,1)
            stress = (local_c @ (b @ u))[...,0]
            sigma = stress[:,:,[0,3,5,3,1,4,5,4,2]].reshape(len(ids),4,3,3)
            local = g @ sigma @ g.transpose(0,1,3,2)
            vertices[sl] = ids
        else:
            local = b.transpose(0,1,3,2) @ (local_c @ b)
            vertices[sl] = (ids[:,:,None]*3+np.arange(3)).reshape(-1,30)
        values[sl] = (local*w[:,:,None,None]).sum(axis=1)
        k += len(ids)
    # Store the upper triangle during assembly to limit peak memory.
    i,j = np.triu_indices(width)
    m = coo_matrix((values[:,i,j].ravel(),(vertices[:,i].ravel(), vertices[:,j].ravel())),
                   shape=(size,size)).tocsr()
    del values,vertices
    m.setdiag(m.diagonal()*.5)
    m = m+m.T
    if geometric:
        m = kron(m,eye(3),format="csr")
    return m.tocsc() if free is None else m[free,:][:,free].tocsc()


def _solve(matrix, loads):
    from scipy.sparse.linalg import splu
    factor = splu(matrix,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.,
                  options={"SymmetricMode":True,"Equil":False})
    if (factor.U.diagonal()<=0).any() or not np.array_equal(factor.perm_r,factor.perm_c):
        raise ValueError("Unstable or poorly constrained solid")
    u = factor.solve(loads)
    residual = np.linalg.norm(matrix @ u - loads,axis=0)/np.maximum(1.,np.linalg.norm(loads,axis=0))
    if not np.isfinite(residual).all() or np.max(residual)>1e-5:
        raise ValueError("Solid equilibrium residual exceeds tolerance")
    return u, residual


def _tip(mesh):
    from anvil.solids import surface_quadrature
    weights = np.zeros(len(mesh.nodes))
    for pair in mesh.face_regions["ymax"]:
        for ids,n,normal,w in surface_quadrature(mesh,pair):
            weights[ids] += n*w*np.linalg.norm(normal)
    if not np.isfinite(weights).all() or weights.sum()<=0:
        raise ValueError("No valid solid tip faces")
    return weights/weights.sum()


def responses(case, density, speeds, progress=None, capture=None, *, grip=None, orthotropic=None, bands=None):
    """Static solid increments. Vary centrifugal prestress with fixed aerodynamic force."""
    from anvil.solids import applied_forces
    mesh = case.mesh
    spins = sorted(set(number(v,"preload rpm") for v in speeds))
    if not spins or spins[0]<0 or spins[-1]>100000 or len(spins)>16:
        raise ValueError("Supply 1-16 distinct preload speeds from zero through 100000 rpm")
    free = np.ones((len(mesh.nodes),3),bool)
    for support in case.supports:
        free[support.node, np.array(support.dofs)-1] = False
    tip = _tip(mesh)
    aero = applied_forces(case)
    body, audit = body_loads(mesh,density,spins[-1]*math.pi/30,[0.,0.,0.],
                             element_density=bands[1] if bands is not None else None)
    if progress:
        progress("Assembling quadratic elements")
    k = structure.grip(grip)
    c = None if orthotropic is None else structure.material(orthotropic)
    if bands is not None:
        if c is not None:
            raise ValueError("Select homogeneous orthotropy or layered material")
        c = bands[0]
    if k:
        p,spring = structure.coupling(mesh,free,k)
    def matrix(preload=None):
        m = _matrix(case,None if k else free.ravel(),preload,c)
        if not k:
            return m
        reduced = (p.T @ m @ p).tocsc()
        return reduced+spring if preload is None else reduced
    def force(load):
        return p.T @ load.ravel() if k else load[free]
    def expand(q):
        if k:
            return (p @ q).reshape(-1,3)
        result = np.zeros_like(body)
        result[free] = q
        return result
    elastic = matrix()
    if progress:
        progress(f"Solving {elastic.shape[0]} free degrees of freedom")
    load = force(aero)
    both, residuals = _solve(elastic,np.column_stack((load,force(body))))
    static = expand(both[:,1])
    geo = matrix(static) if spins[-1] else None
    rows=[]
    for rpm in spins:
        if progress:
            progress(f"Evaluating {rpm:g} rpm preload")
        if rpm:
            fraction = (rpm/spins[-1])**2
            u, residual = _solve(elastic+fraction*geo,load)
        else:
            fraction, u, residual = 0., both[:,0], residuals[0]
        field = expand(u)
        if capture:
            capture(mesh,rpm,field,static*fraction)
        # The KATANA radial axis is +Y. Tangential and axial directions are -X and -Z.
        x,y,z = tip @ field
        rows.append(dict(preload_rpm=rpm,solid_axial_m=float(-z),solid_tangent_m=float(-x),
                         solid_radial_m=float(y),centrifugal_N=float(body[:,1].sum()*fraction),
                         preload_tip_radial_m=float((tip @ static)[1]*fraction),
                         residual=float(residual),aero_work_J=float(.5*(u @ load))))
        if k:
            rows[-1].update(grip_x_rad=float(u[-2]),grip_z_rad=float(u[-1]),
                            grip_energy_J=float(.5*np.dot(k,u[-2:]**2)),
                            preload_grip_x_rad=float(fraction*both[-2,1]),
                            preload_grip_z_rad=float(fraction*both[-1,1]))
    return dict(nodes=len(mesh.nodes),elements=len(mesh.tetrahedra),free_dofs=int(elastic.shape[0]),
                grip_Nm_rad=k,orthotropic=orthotropic,
                mass_kg=audit["mass_kg"],preload_residual=float(residuals[1]),rows=rows)


def compare(run, katana, transfer, density, speeds, divisions=64, progress=None, capture=None,
            *,grip=None,orthotropic=None,layered=None):
    """Match a single uncombined ANVIL transfer to the steady aerodynamic run."""
    audit = json.loads((transfer/"transfer.json").read_bytes())
    raw = (transfer/"solid-case.json").read_bytes()
    if (audit["schema"]!="vortex.anvil/1" or audit.get("body") or
            hashlib.sha256(raw).hexdigest()!=audit["solid_case_sha256"]):
        raise ValueError("Supply the original aero-only ANVIL transfer and matching solid digest")
    import anvil
    import scipy
    from anvil.solids import SolidCase, applied_forces
    rotor, origin, strips, meta = read_run(run,audit["stage"],1)
    if (rotor.phase_deg!=0 or rotor.blade_count!=1 or audit["blade"] not in (None,1)
            or audit["inputs_sha256"]!=meta["inputs_sha256"]
            or audit["katana"]!=verify_export(katana,rotor)
            or audit["frame"]!="KATANA stage local (-y,x,-z)" or audit["support_region"]!="ymin"):
        raise ValueError("Match a single zero-phase KATANA blade, steady run and ymin clamp")
    case = SolidCase.model_validate_json(raw)
    xyz = np.array(case.mesh.nodes)
    fixed = set(case.mesh.region_nodes("ymin"))
    tip = set(case.mesh.region_nodes("ymax"))
    if (not fixed or not tip or case.surface_loads or fixed!={s.node for s in case.supports}
            or any(set(s.dofs)!={1,2,3} for s in case.supports)
            or not np.allclose(xyz[list(fixed),1],0,atol=1e-7)
            or not np.allclose(xyz[list(tip),1],rotor.radius_m,atol=1e-7,rtol=0)):
        raise ValueError("Require full root clamp at zero and tip faces at rotor radius")
    points, forces = in_frame(strips,origin,True)
    check = balance(points,forces,xyz,applied_forces(case))
    young = case.material.young_modulus_pa
    if not isinstance(speeds,(list,tuple)) or not 1<=len(speeds)<=16:
        raise ValueError("Supply one to sixteen preload speeds")
    if orthotropic is not None:
        structure.material(orthotropic)
    span_young = young if orthotropic is None else orthotropic["E_pa"][1]
    bands,shells = None,None
    if layered is not None:
        if orthotropic is not None:
            raise ValueError("Select either a single directional material or a band definition")
        from .solid_layers import sample
        from .surface import assembly
        bands = sample(case.mesh,assembly(rotor,katana/"cad")[0],layered,density)
        shells = layered["shells"]
        span_young = layered["core_E_pa"]
    beams = {rpm:analyze(run,katana=katana,young_pa=span_young,density=density,grip_m=0.,grip=grip,
                         divisions=divisions,preload_rpm=rpm,shells=shells) for rpm in speeds}
    result = responses(case,density,speeds,progress,capture,grip=grip,orthotropic=orthotropic,bands=bands)
    for row in result["rows"]:
        beam = beams[row["preload_rpm"]]
        row.update(beam_root_tension_N=beam["root_tension_N"],beam_mass_kg=beam["modeled_mass_kg"])
        for component in ("axial","tangent"):
            key = component+"_m"
            actual = row["solid_"+key]
            value = beam["stations"][-1][key]
            row["beam_"+key] = value
            row[component+"_error_m"] = value-actual
            row[component+"_error_pct"] = 100*(value-actual)/abs(actual) if abs(actual)>1e-10 else None
    result.update(schema="vortex.solid-comparison/1",anvil=anvil.__version__,scipy=scipy.__version__,
                  inputs_sha256=meta["inputs_sha256"],solid_case_sha256=audit["solid_case_sha256"],
                  balance=check,young_pa=young,poisson=case.material.poisson_ratio,density_kg_m3=density,
                  aero_rpm=rotor.rpm,divisions=divisions,warnings=meta["warnings"],
                  scope="ANVIL C3D10, SciPy static solve with initial stress. Fixed aero. Tip face mean.")
    result["beam_span_modulus_pa"] = span_young
    if bands is not None:
        result["layers"] = bands[2]
        result["core_density_kg_m3"] = result.pop("density_kg_m3")
        result["core_E_pa"] = result.pop("beam_span_modulus_pa")
        result["core_nu"] = layered["core_nu"]
        result.pop("young_pa")
        result.pop("poisson")
        result["warnings"].append("Equivalent material bands. Check resolution before interpreting tip response.")
        if bands[2]["outside_section_points"]:
            result["warnings"].append("Some mesh samples lie outside the interpolated CAD profile.")
    if orthotropic is not None:
        result["warnings"].append("Solid uses orthotropic constants. Beam uses span modulus only.")
    if grip and any(math.hypot(row["grip_x_rad"]+row["preload_grip_x_rad"],
                              row["grip_z_rad"]+row["preload_grip_z_rad"])>.1 for row in result["rows"]):
        result["warnings"].append("Grip rotation exceeds 0.1 rad. Check nonlinear response.")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("run","katana","transfer"):
        p.add_argument(name,type=Path)
    p.add_argument("--density",required=True,type=float)
    p.add_argument("--speeds",nargs="+",required=True,type=float)
    p.add_argument("--divisions",type=int,default=64)
    p.add_argument("--grip",type=float,nargs=2,metavar=("FLAP","EDGE"),help="N m/rad")
    p.add_argument("--orthotropic",type=Path,help="local engineering constants JSON")
    p.add_argument("--layered",type=Path,help="nested materials JSON with core E and Poisson ratio")
    p.add_argument("--vtk",action="store_true",help="write a quadratic volume with displacement at each speed")
    p.add_argument("--out",required=True,type=Path)
    args = vars(p.parse_args())
    out = args.pop("out")
    export_fields = args.pop("vtk")
    frames = []
    def capture(*frame):
        frames.append(frame)
    try:
        if out.exists():
            raise ValueError("Choose a new output directory")
        if export_fields:
            import vtk
            from .displacement import write_response
        if args["layered"] is not None:
            args["layered"] = json.loads(args["layered"].read_text(encoding="utf-8-sig"))
            if not isinstance(args["layered"],dict):
                raise ValueError("Choose a band definition object")
        if args["orthotropic"] is not None:
            args["orthotropic"] = json.loads(args["orthotropic"].read_text(encoding="utf-8-sig"))
            if not isinstance(args["orthotropic"],dict):
                raise ValueError("Choose an engineering constants object")
        r = compare(**args,progress=lambda s:print(s,flush=True),capture=capture if export_fields else None)
        out.mkdir(parents=True)
        if export_fields:
            for i,(row,frame) in enumerate(zip(r["rows"],frames,strict=True),1):
                path = out/f"response-{i:02d}.vtu"
                write_response(path,*frame,r["aero_rpm"])
                row.update(volume=path.name,volume_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        (out/"comparison.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        (out/"tips.csv").write_text(csv_text(r["rows"]),encoding="utf-8",newline="")
        print(csv_text(r["rows"]))
    except (ValueError,RuntimeError,ImportError,ArithmeticError,KeyError,TypeError,OSError,np.linalg.LinAlgError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
