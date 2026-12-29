"""Sequential spin and fixed aerodynamic loading of one posed quadratic solid."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np

from .rotor_static import read_blade, resultants


def inputs(folder, blade):
    from anvil.solids import applied_forces
    rotor = json.loads((folder/"rotor.json").read_bytes())
    if rotor["schema"]!="vortex.rotor-transfer/1" or rotor["source"]["status"]!="eligible":
        raise ValueError("Need eligible aero-only transfer, otherwise spin could be counted twice")
    b, = [b for b in rotor["blades"] if b["blade"]==blade]
    case = read_blade(folder,rotor,b,aero_only=True)
    fixed = sorted(set(case.mesh.region_nodes(b["root"])))
    if (len(fixed)<3 or case.surface_loads or fixed!=sorted(s.node for s in case.supports)
            or any(set(s.dofs)!={1,2,3} for s in case.supports)):
        raise ValueError("Expected one fully clamped root and nodal forces")
    f = applied_forces(case)
    balance = b["balance"]
    if not np.allclose(resultants(np.array(case.mesh.nodes),f),
                       balance["source_force_N"]+balance["source_moment_Nm"],atol=1e-8,rtol=1e-9):
        raise ValueError("Aerodynamic wrench differs from transfer")
    return case,fixed,f,rotor["source"]["rpm"],b["case_sha256"]


def deck(case, fixed, f, rpm, density, *, controls="1e-5"):
    if not all(math.isfinite(x) and x>0 for x in (density,rpm)):
        raise ValueError("Positive rpm and density required")
    if controls not in ("solver","1e-5","1e-6"):
        raise ValueError("Choose solver, 1e-5 or 1e-6 for field controls")
    m = case.material
    lines = ["*HEADING","Vortex spin then dead aerodynamic load in SI","*NODE,NSET=NALL"]
    lines.extend(f"{i},{x:.11e},{y:.11e},{z:.11e}" for i,(x,y,z) in enumerate(case.mesh.nodes,1))
    lines.append("*ELEMENT,TYPE=C3D10,ELSET=BLADE")
    for i,ids in enumerate(case.mesh.tetrahedra,1):
        if len(ids)!=10:
            raise ValueError("Quadratic tetrahedra required")
        lines.append(",".join(map(str,[i]+[j+1 for j in ids])))
    lines.append("*NSET,NSET=ROOT")
    for i in range(0,len(fixed),12):
        lines.append(",".join(str(j+1) for j in fixed[i:i+12]))
    lines.extend(["*MATERIAL,NAME=SCREEN","*ELASTIC",f"{m.young_modulus_pa:.10e},{m.poisson_ratio:.10e}",
                  "*DENSITY",f"{density:.11e}","*SOLID SECTION,ELSET=BLADE,MATERIAL=SCREEN",
                  "*BOUNDARY","ROOT,1,3"])
    for step in (1,2):
        lines.extend(["*STEP,NLGEOM,INC=100","*STATIC"])
        if controls!="solver":
            # Allow cutbacks, but require force convergence even after many Newton iterations.
            tol = controls.replace("1e","1.e")
            lines.extend(["1.,1.,1.e-6,1.","*CONTROLS,PARAMETERS=FIELD",f"{tol},1.e-5,,,{tol}"])
        else:
            lines.append("0.5,1.,1.e-6,1.")
        if step==1:
            lines.extend(["*DLOAD",f"BLADE,CENTRIF,{(rpm*math.pi/30)**2:.11e},0.,0.,0.,0.,0.,1."])
        else:
            # Keep the first step's body load active via the default modification semantics.
            lines.append("*CLOAD")
            lines.extend(f"{i+1},{j+1},{f[i,j]:.11e}" for i,j in zip(*np.nonzero(f)))
        lines.extend(["*NODE PRINT,NSET=NALL,FREQUENCY=99999","U,RF","*END STEP"])
    return "\n".join(lines)+"\n"


def launch(out, data, ccx, threads=4, timeout=3600):
    exe = Path(ccx).resolve(strict=True)
    if not 1<=threads<=64:
        raise ValueError("Expected 1 to 64 threads")
    out.mkdir(parents=True,exist_ok=False)
    (out/"job.inp").write_bytes(data.encode("ascii"))
    with (out/"job.log").open("wb") as log:
        subprocess.run([str(exe),"-i","job"],cwd=out,stdout=log,stderr=subprocess.STDOUT,
                       env=dict(os.environ,OMP_NUM_THREADS=str(threads),NUMBER_OF_CPUS=str(threads),
                                PASTIX_NUM_THREADS=str(threads),PASTIX_MIXED_PRECISION="0",
                                MKL_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"),
                       timeout=timeout,check=True)


def fields(out, n):
    """Accept only complete, numbered NALL fields at both converged endpoints."""
    log = (out/"job.log").read_text(errors="replace")
    if "Job finished" not in log or "*ERROR" in log.upper():
        raise ValueError("CalculiX job failed or incomplete")
    rows = [s.split() for s in (out/"job.sta").read_text().splitlines()[2:] if s.strip()]
    counts = []
    for k in (1,2):
        done = [r for r in rows if len(r)==7 and int(r[0])==k and r[2].isdigit()]
        if (not done or float(done[-1][5])!=1. or float(done[-1][4])!=k
                or [int(r[1]) for r in done]!=list(range(1,len(done)+1))):
            raise ValueError("Missing converged static step")
        counts.append(len(done))
    data = []
    with (out/"job.dat").open() as file:
        lines = (line for line in file if line.strip())
        for line in lines:
            i = len(data)
            if "".join(line.split()) in (f"STEP{i//2+1}",f"INCREMENT{counts[min(i//2,1)]}"):
                continue
            kind = ("displacements","forces")[i%2]
            if (i>=4 or not line.strip().startswith(kind+" (") or "for set NALL" not in line
                    or float(line.split()[-1])!=i//2+1):
                raise ValueError("Unexpected field or load step")
            block = np.loadtxt([next(lines,"") for _ in range(n)])
            if (block.shape!=(n,4) or not np.isfinite(block).all()
                    or not np.array_equal(block[:,0],np.arange(1,n+1))):
                raise ValueError("Incomplete or invalid node field")
            data.append(block[:,1:])
    if len(data)!=4:
        raise ValueError("Expected displacements and forces for both steps")
    return counts,data


def centrifugal(case, current, rpm, density):
    """Consistent loads in the current configuration, integrated over reference volume."""
    from anvil.solids import GAUSS,shape
    from .solid import _geometry
    N = np.array([shape(l)[0] for l in GAUSS])
    forces = np.zeros_like(current)
    for ids,_,w in _geometry(case.mesh):
        acc = (N@current[ids])*(rpm*math.pi/30)**2*np.array([1.,1.,0.])
        np.add.at(forces,ids,N.T@(acc*(w*density)[:,:,None]))
    return forces


def evaluate(out, case, fixed, f, rpm, density, *, vtk=False):
    x = np.asarray(case.mesh.nodes)
    counts,data = fields(out,len(x))
    free = np.ones(len(x),bool)
    free[fixed] = False
    steps = []
    for k,(u,rf) in enumerate(zip(data[::2],data[1::2])):
        y = x+u
        loads = centrifugal(case,y,rpm,density)+k*f
        support = resultants(y[fixed],rf[fixed]-loads[fixed])
        total = resultants(y,loads)
        err = np.abs(total+support)
        scale = np.maximum(1.,np.abs(total))
        closure = np.abs(resultants(y,rf))
        nodal = float(abs((rf-loads)[free]).max())
        if (np.any(u[fixed]) or not np.isfinite(err).all() or nodal>1.e-3+5.e-4*abs(loads[free]).max() or
                np.any(err>5.e-4*scale+1.e-3) or np.any(closure>5.e-4*scale+1.e-3)):
            raise ValueError(f"Unbalanced step {k+1} or moving root. Reaction error {err}, RF sum {closure}, free {nodal}")
        peak = np.linalg.norm(u,axis=1)
        node = int(np.argmax(peak))
        steps.append(dict(load=("spin","spin+air")[k],increments=counts[k],peak_node=node,
                          peak_m=float(peak[node]),displacement_m=u[node].tolist(),
                          applied=total.tolist(),reaction=support.tolist(),
                          max_force_error_N=float(max(err[:3])),max_moment_error_Nm=float(max(err[3:])),
                          max_free_error_N=nodal))
    span = np.ptp(np.linalg.norm(x[:,:2],axis=1))
    if vtk:
        from .displacement import write_fields
        write_fields(out/"response.vtu",case.mesh,
                     {"combined_m":data[2],"spin_m":data[0],"aero_increment_m":data[2]-data[0]},
                     {"magnitude_mm":np.linalg.norm(data[2],axis=1)*1000,"clamped":~free},
                     {"rpm":rpm,"density_kg_m3":density})
    return dict(steps=steps,radial_span_m=float(span),peak_over_span_pct=float(100*steps[-1]["peak_m"]/span),
                air_increment_m=float(np.linalg.norm(data[2]-data[0],axis=1).max()))


def study(folder, out, ccx, density, blade=1, threads=4, *, collect=False,controls="1e-5",vtk=False):
    case,fixed,f,rpm,digest = inputs(folder,blade)
    data = deck(case,fixed,f,rpm,density,controls=controls)
    if not collect:
        launch(out,data,ccx,threads)
    if (out/"job.inp").read_bytes()!=data.encode():
        raise ValueError("Input deck differs from the requested study")
    if (out/"report.json").exists():
        raise ValueError("Output already has a report")
    result = evaluate(out,case,fixed,f,rpm,density,vtk=vtk)
    files = {p:hashlib.sha256((out/p).read_bytes()).hexdigest()
             for p in ("job.inp","job.sta","job.log","job.dat")}
    if vtk:
        files["response.vtu"] = hashlib.sha256((out/"response.vtu").read_bytes()).hexdigest()
    source = json.loads((folder/"rotor.json").read_bytes())["source"]
    report = dict(schema="vortex.nlgeom/1",blade=blade,case_sha256=digest,files=files,controls=controls,
                  pose=source["pose"],source_case_sha256=source["case_sha256"],
                  nodes=len(f),elements=len(case.mesh.tetrahedra),rpm=rpm,density_kg_m3=density,
                  E_pa=case.material.young_modulus_pa,nu=case.material.poisson_ratio,**result,
                  scope="Screening. Fixed root, isotropic C3D10, static centrifugal then dead strip forces.")
    with (out/"report.json").open("x") as file:
        json.dump(report,file,indent=2,allow_nan=False)
    return report


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("transfer",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--blade",type=int,default=1)
    p.add_argument("--density",type=float,required=True,help="Bulk density in kg/m3")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--controls",choices=["solver","1e-5","1e-6"],default="1e-5")
    p.add_argument("--vtk",action="store_true",help="Write displacement vectors to response.vtu")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--ccx",type=Path)
    mode.add_argument("--collect",action="store_true",help="Verify existing solver files against the regenerated deck")
    a = p.parse_args()
    print(json.dumps(study(a.transfer,a.output,a.ccx,a.density,a.blade,a.threads,collect=a.collect,
                           controls=a.controls,vtk=a.vtk),indent=2))
