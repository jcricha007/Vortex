"""Apply the rotating beam at zero speed to a second ECN test blade."""
import argparse
import json
from pathlib import Path

import numpy as np

from tools.stiffness_study import BLADE,checks
from vortex.spin import Blade


def cantilever(load_m,tip_m,rigidity,force,direction,n):
    """Use the existing two-zone fit, with a node at each gauge and stiffness break."""
    nodes = np.unique(np.r_[np.linspace(0,tip_m,n+1),load_m/2,load_m])
    nodes = nodes[np.r_[True,np.diff(nodes)>1.e-10]]
    x = np.zeros((len(nodes),3))
    x[:,0] = nodes
    EI = np.where(nodes[:-1]<load_m/2,rigidity[0],rigidity[1])
    stiffness = (EI/np.diff(nodes))[:,None,None]*np.eye(3)
    # Mass is inactive at zero speed. Only the selected bending plane is loaded.
    b = Blade(x,x,np.ones(len(x)),np.zeros((len(x),2,2)),stiffness,(x[:-1]+x[1:])*.5)
    f = np.zeros_like(x)
    axis = 2 if direction=="flap" else 1
    f[np.argmin(abs(nodes-load_m)),axis] = force
    state = b.solve(f,0.,steps=2,tolerance=1.e-7)
    return nodes,state["center"][:,axis]*1000,state["history"][-1]["residual_Nm"]


def compare():
    earlier = checks()["blades"]
    rows = []
    for direction in ("flap","edge"):
        source = [r for r in earlier if r["model"]=="two-zone" and r["direction"]==direction]
        calibration = [r for r in source if r["role"]=="calibration"]
        other = [r for r in source if r["role"]=="other specimen"]
        if ([r["blade"] for r in calibration]!=["66 pre"]*2 or
                [r["blade"] for r in other]!=["67 pre"]*2):
            raise ValueError("Calibration and holdout specimens must remain separate")
        reference = calibration[0]
        for n in (32,64,128):
            x,y,residual = cantilever(reference["load_m"],calibration[1]["gauge_m"],
                            reference["fit"]["EI_Nm2"],reference["force_N"],direction,n)
            for r in other:
                predicted = float(np.interp(r["gauge_m"],x,y))
                rows.append(dict(direction=direction,divisions=n,gauge_m=r["gauge_m"],load_N=r["force_N"],
                    measured_mm=r["measured_mm"],predicted_mm=predicted,residual_Nm=residual,
                    error_pct=100*(predicted/r["measured_mm"]-1),EI_Nm2=reference["fit"]["EI_Nm2"]))
    return dict(schema="vortex.rotating-reference/1",source=BLADE,table="5.5-8",calibration="66 pre",
                holdout="67 pre",rows=rows,scope="Nonrotating ECN static gauges. The two-zone linear fit "
                "uses blade 66 only. No validation of centrifugal force, DF-01 grips or materials.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    with p.parse_args().out.open("x",encoding="utf8") as stream:
        json.dump(compare(),stream,indent=2,allow_nan=False)
