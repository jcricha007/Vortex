"""Controlled stage-load sensitivities for the 80 mm Nagashima hover pair."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from .case import MAX_CELLS,Case
from .interaction import REFERENCE, check_start, reference, _trial
from .output import csv_text
from .polars import PolarGrid
from .sectionmodel import predict
from .surface import symmetric_section


def computed_section(provider):
    """Numerical alternative to the generic section law at the same nominal thickness."""
    x,y = symmetric_section(256)
    xy = np.column_stack((np.r_[x,x[0]],np.r_[y,y[0]]))
    re,a = (v.ravel() for v in np.meshgrid(np.geomspace(60000.,650000.,24),
                                           np.arange(-10.,16.),indexing="ij"))
    cl,cd,q = predict(provider,xy,re,a,"medium",9.)
    _,_,check = predict(provider,xy,re,a,"small",9.)
    rows = np.column_stack((np.zeros_like(re),re,np.zeros_like(re),a,cl,cd,np.minimum(q,check)))
    return PolarGrid(dict(source=f"Computed | NeuralFoil {provider.__version__} medium checked with "
                         "small Ncrit 9 | closed 12% symmetric section",rows=rows.tolist())).data


def matrix(c,grid=None):
    """Alter one assumption at a time. Hold physical disk spacing and controls fixed."""
    if not reference(c):
        raise ValueError("Use the unchanged Nagashima pair")
    yield "nominal",c,0.
    for shift in (-.5,.5):
        yield f"offset{shift:+g}",c,shift
    for factor in (.5,2.):
        yield f"diffusion{factor:g}",replace(c,eddy_viscosity_ratio=c.eddy_viscosity_ratio*factor),0.
    for cut in (.18,.24):
        # The generic rectangular section must extend to the new effective root.
        sections = ((cut,*c.sections[0][1:]),c.sections[-1])
        yield f"root{cut:g}",replace(c,root_cutout=cut,sections=sections),0.
    if grid:
        yield "computed",replace(c,polar_grid=grid),0.


def solve(job):
    label,c,shift,seed,tol,travel = job
    warm = _trial(c,None,1,2,seed,shift_cells=shift,min_travel_R=travel)
    cold = _trial(c,None,2,2,shift_cells=shift,min_travel_R=travel)
    check = check_start(warm,cold,tol)
    row = dict(variant=label,cells=c.cells_per_radius,shift_cells=shift,
               spacing_R=c.secondary["spacing_R"],root=c.root,eddy_ratio=c.eddy_viscosity_ratio,
               seed=seed,tolerance_pct=tol,min_travel_R=travel,status=warm["status"],reason=warm["reason"],
               max_difference_pct=check["maximum_pct"],cold_steps=cold.get("steps"),
               warm_steps=warm.get("steps"),coarse_steps=(warm["initialization"] or {}).get("steps"))
    # A changed root is a different physical blade. Keep the observations off it.
    obs = reference(c)
    for i,key in enumerate(("upper","lower")):
        for mode,trial in (("uniform",cold),("seeded",warm)):
            row[f"{key}_{mode}_CT"] = trial["stages"][i]["summary"]["CT"] if trial["stages"] else None
        value = row[key+"_uniform_CT"]
        row[key+"_bias_pct"] = 100*(value/obs[i]-1) if obs and check["passed"] else None
    print(c.cells_per_radius,label,row["status"],row["max_difference_pct"],flush=True)
    return dict(row=row,initialization=warm["initialization"],starts=check,
                history=warm["history"],warnings=warm["warnings"],uniform_reason=cold["reason"])


def compare(trials):
    baselines = {r["row"]["cells"]:r["row"] for r in trials if r["row"]["variant"]=="nominal"}
    for trial in trials:
        row = trial["row"]
        base = baselines[row["cells"]]
        for key in ("upper","lower"):
            ct = key+"_uniform_CT"
            row[key+"_delta_pct"] = (100*(row[ct]/base[ct]-1)
                if row["status"]==base["status"]=="eligible" else None)
    return [t["row"] for t in trials]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--cells",type=int,nargs="+",default=[19,38])
    p.add_argument("--seed",type=int,default=16)
    p.add_argument("--max-steps",type=int,default=18000)
    p.add_argument("--min-travel",type=float,default=10.,help="minimum flow travel on each target grid in radii")
    p.add_argument("--alignment-only",action="store_true",
                   help="omit the diffusion and root variations")
    p.add_argument("--jobs",type=int,choices=range(1,9),default=1)
    p.add_argument("--computed",action="store_true",help="include the optional NeuralFoil section")
    args = p.parse_args()
    if not 10<=args.min_travel<=1000:
        p.error("Require minimum travel from 10 to 1000 radii")
    if (len(set(args.cells))!=len(args.cells) or not 8<=args.seed<min(args.cells)
            or max(args.cells)>MAX_CELLS or len(args.cells)>8 or not 1<=args.max_steps<=20000):
        p.error("Use up to eight distinct resolutions above the 8+ cell seed, at most 60, and 1-20000 steps")
    grid = None
    if args.computed:
        import neuralfoil
        grid = computed_section(neuralfoil)
    base = replace(Case.read(REFERENCE),max_steps=args.max_steps)
    jobs = [(key,c,offset,args.seed,.3,args.min_travel) for n in args.cells
            for key,c,offset in matrix(replace(base,cells_per_radius=n),grid)
            if not (args.alignment_only and key.startswith(("diffusion","root")))]
    args.out.mkdir(parents=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        trials = list(pool.map(solve,jobs))
    rows = compare(trials)
    report = dict(schema="vortex.stage-audit/1",case=base.data(),grid=grid,trials=trials,
                  scope="Fixed 80 mm separation. Uniform CT scored only when both starts agree. "
                        "Shift changes distances to the axial boundaries by half a cell. "
                        "A changed root has no measured comparison. No coefficient fitting.")
    (args.out/"audit.json").write_text(json.dumps(report,allow_nan=False),encoding="utf8")
    (args.out/"stages.csv").write_text(csv_text(rows),encoding="utf8",newline="")


if __name__=="__main__":
    main()
