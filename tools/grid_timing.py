"""Time matched steady solver steps on NumPy and optional accelerated paths."""
import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
import statistics
import time
from unittest.mock import patch

import numpy as np

from vortex.case import Case
from vortex.interaction import REFERENCE
from vortex.solver import Run


def benchmark(case,steps,repeats):
    if not 1<=steps<=1000 or not 2<=repeats<=20:
        raise ValueError("Choose 1 to 1000 steps per block and 2 to 20 blocks")
    with patch.dict(os.environ,{"VORTEX_TRANSPORT_LIBRARY":""}),patch.dict("sys.modules",{"scipy.fft":None}):
        plain = Run(case)
    fast = Run(case)
    runs = {"numpy":plain,"selected":fast}
    loads = {name:r.sample_all() for name,r in runs.items()}
    def advance(name,n):
        r = runs[name]
        for _ in range(n):
            r.advance(loads[name])
            loads[name] = r.sample_all()
    for name in runs:
        advance(name,5)
    samples = []
    for i in range(repeats):
        for name in (list(runs) if i%2==0 else list(reversed(runs))):
            t0,c0 = time.perf_counter(),time.process_time()
            advance(name,steps)
            samples.append(dict(block=i,backend=name,wall_s=time.perf_counter()-t0,cpu_s=time.process_time()-c0))
    deltas = {}
    for key in ("u","v","angular","p"):
        a,b = getattr(plain,key),getattr(fast,key)
        np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
        deltas[key] = float(abs(a-b).max())
    medians = {name:statistics.median(s["wall_s"] for s in samples if s["backend"]==name) for name in runs}
    return dict(schema="vortex.grid-timing/1",cells_per_radius=case.cells_per_radius,
                native=fast.grid.native is not None,fast_transform=fast.grid.dct is not None,
                warmup_steps=5,steps_per_block=steps,repeats=repeats,final_step=fast.steps,
                samples=samples,median_seconds=medians,wall_ratio=medians["numpy"]/medians["selected"],
                max_abs_difference=deltas,
                scope="Paired advancing steps including load sampling. Excludes setup, reporting and convergence.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=int,default=40)
    p.add_argument("--steps",type=int,default=100)
    p.add_argument("--repeats",type=int,default=6)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    result = benchmark(replace(Case.read(REFERENCE),cells_per_radius=a.cells),a.steps,a.repeats)
    with a.out.open("x",encoding="utf8") as f:
        json.dump(result,f,allow_nan=False,indent=2)
    print(result["median_seconds"],result["wall_ratio"],result["max_abs_difference"])
