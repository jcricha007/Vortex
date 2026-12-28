"""Replay the UIUC Volume 1 APC Slow Flyer 10 x 4.7 campaign from local tables."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from .measure import statistics_for
from .output import csv_text
from .propbench import geometry, with_profiles, compare, paired

SOURCE = "https://m-selig.ae.illinois.edu/props/volume-1/data/"
PLANFORM = "apcsf_10x4.7_geom.txt"
# Normalize whitespace only so the same published tables work with CRLF or LF.
TABLES = {
    "apcsf_10x4.7_geom.txt": "99d12b8272e3b0fb7eeb42d2b462ddc86fe8df208d062d6f3f50c93ccf9d4f21",
    "apcsf_10x4.7_kt0836_4014.txt": "4e946daa427786cb5fedf871845f6f1300143c76779106df5c753e9d24a04a07",
    "apcsf_10x4.7_kt0837_5018.txt": "7db02d9e189c92c79524e478dea164f5d3444937953db6360ff104607bf77c9f",
    "apcsf_10x4.7_rd0838_4997.txt": "5f7f4267201994ea914ebae3b0e2d2d47c7740fb894e74943f9448b9ac892e49",
    "apcsf_10x4.7_rd0839_6023.txt": "b4c42e4f983373747f5d45abecbf2c9a4ce82f2e91caa10d3914d2f545df846f",
    "apcsf_10x4.7_rd0840_6020.txt": "129a311772378594f7df862099b4823c3191328ae7a92010e10c73519fc71ac2",
    "apcsf_10x4.7_rd0841_6512.txt": "e584dfdb4f41b6ce42399fe5e8fb7adc19b0c344c7375b80e9ef1c4f87fa97e5",
    "apcsf_10x4.7_rd0842_6513.txt": "927c272c9f421de132aa96b81d7e258fee255bba587720a6b3a4c11ee2251f39",
    "apcsf_10x4.7_static_kt0835.txt": "7d242ee613c447b95bcfec1ff989a5f93b866d31d1d12680e1f849f152296d15"
}


def verified(name,text):
    digest = hashlib.sha256(" ".join(text.split()).encode()).hexdigest()
    if name not in TABLES or digest!=TABLES[name]:
        raise ValueError("Unexpected UIUC table or revision: "+name)
    return text


def summarize(pairs):
    results,common,coverage = [],[[],[]],[]
    for name,base,profile in pairs:
        match = paired(base,profile)
        for i,r in enumerate((base,profile)):
            if r["source"]!=name:
                raise ValueError("Measurement source does not match this run")
            c = r["case"]
            if any(c[k]!=base["case"][k] for k in ("sections","radius_m","blade_count","root_cutout",
                                                    "collective_deg","density_kg_m3","cells_per_radius")):
                raise ValueError("Models must use identical geometry and operating settings")
            counts = Counter()
            for row in r["rows"]:
                use = row["sample"] in match["samples"]
                if use:
                    common[i].append(row)
                if row["quantity"]=="prop_CT":
                    counts[row["status"]]+=1
                results.append(dict(table=name,model=("generic","camber")[i],common=use,**row))
            coverage.append(dict(table=name,model=("generic","camber")[i],total=sum(counts.values()),
                                 common=len(match["samples"]),**{k:counts[k] for k in
                                 ("compared","excluded","review","unsettled","failed")}))
    return dict(coverage=coverage,rows=results,statistics={
        k:statistics_for(rows,("prop_CT","prop_CP","eta"))
        for k,rows in zip(("generic","camber"),common)})


def campaign(folder,e63,clarky):
    tables = {name:verified(name,(folder/name).read_text(encoding="utf-8-sig")) for name in TABLES}
    base = geometry(tables.pop(PLANFORM),.254,2,name="APC Slow Flyer 10x4.7 | UIUC Volume 1")
    profile = with_profiles(base,[(.70,e63),(.95,clarky)])
    pairs = []
    for name,text in tables.items():
        rpm = None if "static" in name else int(Path(name).stem[-4:])
        pairs.append((name,compare(base,text,name,rpm),compare(profile,text,name,rpm)))
    return dict(schema="vortex.uiuc-campaign/1",source=SOURCE,tables=TABLES,
                baseline=base.data(),alternative=profile.data(),**summarize(pairs),
                scope="Published approximate geometry. Exact production revision unknown. "
                      "Only common powered points passing both screens contribute to statistics.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("e63",type=Path)
    p.add_argument("clarky",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose a new output folder")
        report = campaign(args.folder,args.e63,args.clarky)
        args.out.mkdir(parents=True)
        for k in ("rows","coverage"):
            (args.out/(k+".csv")).write_text(csv_text(report[k]),encoding="utf8",newline="")
        (args.out/"campaign.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
