"""Check the static beam and estimate how well rigidity transfers to a second blade."""
import argparse
import json
from pathlib import Path

import numpy as np

from vortex.beam import solve
from vortex.stiffness import flexibility_weights, identify_flexure

GLASS = "https://www.ijera.com/papers/Vol4_issue9/Version%206/T4906142147.pdf"
CARBON = "https://digital.lib.washington.edu/bitstreams/4a6e1c2c-b732-4199-a485-271c0d6407bf/download"
BLADE = "https://publications.tno.nl/publication/34628012/vs1e80/c00055.pdf"


def checks():
    # Abhinay and Rao, geometry on p. 142–143 and Table 4.
    shape = np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*[.012,.008]
    out = []
    for force,mm in zip(range(5,26,5), [1.3166,2.6333,3.9500,5.2666,6.5833],strict=True):
        trial = solve([0.,.7],[shape]*2,0.,[[.7,0,force]],53e9,.6/(.7*.024*.016),0.)
        tip = trial["stations"][-1]["axial_m"]*1e3
        out.append(dict(load_N=force, measured_mm=mm, computed_mm=tip, error_mm=tip-mm))
    # Babuska, Table 3.2. At fixed geometry and load the displacement scales as 1/E.
    material = []
    for process,axial,three,bend in (("hot press 8",174.3,167.2,142.2),
                                     ("autoclave 8",168.5,156.6,143.8),
                                     ("autoclave 16",162.4,149.5,137.1)):
        material.append(dict(laminate=process, tensile_GPa=axial, three_point_GPa=three,
                             cantilever_GPa=bend, displacement_bias_tensile_pct=100*(bend/axial-1),
                             displacement_bias_three_point_pct=100*(bend/three-1)))

    # ECN-C-00-055 Table 5.5-8. Keep all gauges for #67 out of calibration.
    a,b = 7.65,12.65
    trials = []
    for direction,force,local,tips in (("flap",24723,[192,188,191,187],[504,497,502,None]),
                                      ("edge",14809,[46,48,48,51],[94,98,102,None])):
        samples = [(a,a,force,local[0]/1000),(a,b,force,tips[0]/1000)]
        for model,train,cuts in (("uniform",samples[:1],[]),("two-zone",samples,[a/2])):
            fit = identify_flexure(train,cuts)
            for i,blade in enumerate(("66 pre","66 post","67 pre","67 post")):
                for gauge,mm in ((a,local[i]),(b,tips[i])):
                    if mm is None:
                        continue  # The post-fatigue tip of blade 67 had been removed.
                    y = float(force*1000*(flexibility_weights(a,gauge,cuts)@(1/np.array(fit["EI_Nm2"]))))
                    role = ("calibration" if i==0 and (gauge==a or cuts) else
                            "gauge holdout" if i==0 else "other specimen" if i==2 else "post fatigue")
                    trials.append(dict(blade=blade, direction=direction, model=model, role=role,
                                       fit=fit, force_N=force, load_m=a, gauge_m=gauge, measured_mm=mm,
                                       computed_mm=y, error_mm=y-mm, bias_pct=100*(y/mm-1)))
    return dict(schema="vortex.stiffness-study/1", glass=out, carbon=material, blades=trials,
                sources=[GLASS,CARBON,BLADE],
                scope="Glass values closely track the closed form. Carbon columns compare test methods. "
                      "The ECN models are calibrated to blade 66 before fatigue only. "
                      "The two-zone fit uses both gauges and identifies no stiffness beyond the applied load.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    result = checks()
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2,allow_nan=False)
