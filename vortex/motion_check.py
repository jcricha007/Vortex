"""Check angular coverage and predict each observation with that sample omitted."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .observations import samples
from .output import csv_text


def _score(point,channel,order,measurements):
    meta = dict(point=point,channel=channel,order=order)
    summary = dict(**meta,count=len(measurements),status="withheld",reason="",
                   condition=None,peak_leverage=None,rms=None,holdout_rms=None,holdout_max=None)
    if len(measurements)<2*order+2:
        summary["reason"] = "Insufficient samples for an independent holdout"
        return summary,[],None
    t,r = np.array(list(measurements)).T
    values = np.array(list(measurements.values()))
    columns = [np.ones_like(t)]
    for k in range(1,order+1):
        columns.extend((r*np.cos(k*t),r*np.sin(k*t)))
    matrix = np.column_stack(columns)
    coeff,_,rank,s = np.linalg.lstsq(matrix,values,rcond=None)
    if rank<matrix.shape[1] or s[0]/s[-1]>100:
        summary["reason"] = "Insufficient independent azimuth coverage"
        return summary,[],None
    # For linear least squares the exact omitted residual is e_i/(1-h_ii).
    q,_ = np.linalg.qr(matrix,mode="reduced")
    leverage = (q*q).sum(axis=1)
    summary.update(condition=float(s[0]/s[-1]),peak_leverage=float(leverage.max()))
    # sigma_min(A without row i) >= sigma_min(A) * sqrt(1-h_ii).
    # Use this conservative bound on the condition of every reduced fit.
    if 1-leverage.max()<(summary["condition"]/100)**2:
        summary["reason"] = "Coverage depends on individual samples"
        return summary,[],None
    estimate = matrix@coeff
    error = estimate-values
    held = error/(1-leverage)
    def rms(x):
        return float(np.sqrt(np.mean(x*x)))
    summary.update(status="scored",rms=rms(error),holdout_rms=rms(held),
                   holdout_max=float(abs(held).max()))
    rows = [dict(**meta,azimuth_deg=math.degrees(angle),r_over_R=radius if channel=="induced_m_s" else None,
                 observed=float(y),fit=float(y+e),held_out=float(y+delta),error=float(delta))
            for (angle,radius),y,e,delta in zip(measurements,values,error,held,strict=True)]
    return summary,rows,dict(**meta,coefficients=coeff.tolist())


def check(text,max_order=4):
    if type(max_order)!=int or not 1<=max_order<=6:
        raise ValueError("Choose 1 to 6 harmonics")
    summary,holdout,models = [],[],[]
    for point,(flap,inflow) in samples(text).items():
        for channel,data,limit in (("flap_deg",flap,max_order),("induced_m_s",inflow,1)):
            if not data:
                continue
            for order in range(1,limit+1):
                row,residuals,model = _score(point,channel,order,data)
                summary.append(row)
                holdout.extend(residuals)
                if model:
                    models.append(model)
    return dict(schema="vortex.motion-check/1",sha256=hashlib.sha256(text.encode()).hexdigest(),
                summary=summary,holdout=holdout,models=models,
                scope="One sample omitted at a time within each point. Higher harmonics are diagnostic only.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations",type=Path)
    p.add_argument("--max-order",type=int,default=4)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        report = check(args.observations.read_text(encoding="utf-8-sig"),args.max_order)
        body = json.dumps(report,indent=2,allow_nan=False)+"\n"
        args.out.mkdir(parents=True)
        (args.out/"motion.json").write_text(body,encoding="utf-8")
        for name in ("summary","holdout"):
            if report[name]:
                (args.out/(name+".csv")).write_text(csv_text(report[name]),encoding="utf-8",newline="")
        print(csv_text(report["summary"]),end="")
    except (ValueError,OSError,ArithmeticError,np.linalg.LinAlgError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
