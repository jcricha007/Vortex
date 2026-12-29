"""Recompute shaft errors from the archived APC campaign and a new viscous case."""
import argparse
import json
from pathlib import Path
import statistics
import zipfile

from vortex.campaign import TABLES, PLANFORM, verified
from vortex.case import Case
from vortex.output import csv_text
from vortex.propbench import compare, geometry
from vortex.shaft import equivalent

MODELS = ("generic", "camber", "computed")
BASE = Path(__file__).resolve().parents[1]/"validation"/"Vortex-0.5.10-Studies.zip"


def summarize(rows, case):
    groups = {}
    for row in rows:
        if row["quantity"] != "prop_CP":
            continue
        key = (row["table"], row["sample"])
        g = groups.setdefault(key,{})
        if row["model"] not in MODELS or row["model"] in g:
            raise ValueError("Unexpected or duplicate model")
        g[row["model"]] = row
    result = []
    for (table, sample), group in groups.items():
        if set(group)!=set(MODELS) or len({(v["J"],v["rpm"],v["measured"]) for v in group.values()})!=1:
            raise ValueError("Use all three models at the same measured points")
        common = all(v["status"]=="compared" for v in group.values())
        for model in MODELS:
            r = group[model]
            ref = equivalent(r["measured"],r["rpm"],case)
            est = equivalent(r["predicted"],r["rpm"],case) if r["predicted"] is not None else {}
            row = dict(table=table, sample=sample, rpm=r["rpm"], J=r["J"], model=model, common=common,
                       status=r["status"], measured_CP=r["measured"], computed_CP=r["predicted"],
                       limits=r["section_limits"], flagged_torque_share=r["flagged_torque_share"])
            for k,v in ref.items():
                row["ref_"+k], row["computed_"+k] = v, est.get(k)
                row["error_"+k] = est[k]-v if est else None
            result.append(row)
    scores = []
    for model in MODELS:
        for name in ("static", "tunnel", "common"):
            subset = [r for r in result if r["model"]==model and (
                r["common"] if name=="common" else r["status"]=="compared"
                and ("static" in r["table"])==(name=="static"))]
            record = dict(model=model, group=name, count=len(subset))
            for k in ("prop_CQ","shaft_W","signed_Nm"):
                values = [r["error_"+k] for r in subset]
                record["bias_"+k] = statistics.mean(values) if values else None
                record["mae_"+k] = statistics.mean(map(abs,values)) if values else None
            scores.append(record)
    return result, scores


def study(folder, case, evaluate=compare):
    tables = {n:verified(n,(folder/n).read_text(encoding="utf-8-sig")) for n in TABLES}
    base = geometry(tables.pop(PLANFORM),.254,2)
    for k,v in base.data().items():
        if k not in ("source_notes","name","polar_grid") and getattr(case,k)!=v:
            raise ValueError("Different APC input: "+k)
    if not case.polar_grid:
        raise ValueError("Supply the computed APC polar case")
    with zipfile.ZipFile(BASE) as archive:
        original = json.loads(archive.read("02-test/APC/campaign.json"))
    if original["tables"]!=TABLES:
        raise ValueError("Reference campaign changed")
    rows = original["rows"]
    for name,text in tables.items():
        rpm = None if "static" in name else int(Path(name).stem[-4:])
        result = evaluate(case,text,name,rpm)
        if Case.parse(result["case"])!=case or result["source"]!=name:
            raise ValueError("Case or table changed")
        rows.extend(dict(table=name,model="computed",**r) for r in result["rows"])
    return summarize(rows,case)


def write(folder, result):
    folder.mkdir(parents=True)
    for name,records in zip(("points","scores"), result, strict=True):
        (folder/(name+".csv")).write_text(csv_text(records), encoding="utf8", newline="")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tables", type=Path)
    p.add_argument("case", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists():
        p.error("Use a new results directory")
    write(a.out,study(a.tables, Case.read(a.case)))
