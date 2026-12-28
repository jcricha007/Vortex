"""Check repository ZIP contents and recompute comparison metrics without extracting."""
import argparse
import csv
from dataclasses import replace
import hashlib
import io
import json
import math
from pathlib import Path, PurePosixPath
import statistics
import zipfile

FOLDER = Path(__file__).resolve().parents[1]/"validation"
LATEST = "Vortex-0.5.10-Studies.zip"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify(path, record):
    require(path.stat().st_size==record["bytes"] and digest(path.read_bytes())==record["sha256"],
            f"Changed archive {path.name}")
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        require(len(names)==len(set(names))==record["entries"],"Duplicate or missing archive members")
        for name in names:
            p = PurePosixPath(name)
            require(not p.is_absolute() and ".." not in p.parts and "\\" not in name and ":" not in name,
                    f"Invalid member {name}")
        require(z.testzip() is None,"Failed ZIP CRC")
        if "SHA256SUMS.txt" in names:
            remaining = set(names)-{"SHA256SUMS.txt"}
            for line in z.read("SHA256SUMS.txt").decode().splitlines():
                sha,member = line.split("  ",1)
                require(member in remaining and digest(z.read(member))==sha,f"Bad checksum for {member}")
                remaining.remove(member)
            require(not remaining,"Incomplete member checksums")
        else:
            require(path.name=="Vortex-FPV-Polar-Request.zip","Missing member manifest")


def recompute(report):
    common = {}
    records = {}
    for row in report["rows"]:
        key = (row["table"],row["sample"],row["quantity"])
        pair = records.setdefault(key,{})
        require(row["model"] not in pair,"Duplicate model observation")
        pair[row["model"]] = row
    for key,pair in records.items():
        a,b = pair["generic"],pair["camber"]
        require(all(a[k]==b[k] for k in ("measured","J","rpm")),"Unmatched test conditions")
        use = a["status"]==b["status"]=="compared"
        require(a["common"]==b["common"]==use,"Mismatched screening")
        if use:
            for model,sample in pair.items():
                common.setdefault((model,key[-1]),[]).append(abs(sample["predicted"]-sample["measured"]))
    count = sum(k[-1]=="prop_CT" for k in records)
    require(count==129 and len(common)==6,"Missing UIUC campaign rows")
    for (model,quantity),errors in common.items():
        s = report["statistics"][model][quantity]
        require(s["count"]==len(errors)==28 and math.isclose(statistics.mean(errors),s["mae"],rel_tol=1e-10),
                f"Different paired {model} {quantity} error")
    return count,len(common[("camber","prop_CT")])


def check_transfer(folder,z):
    """Match the tested document bytes, including the selected structural refinement."""
    with (zipfile.ZipFile(folder/"Vortex-0.5.8-Hover.zip") as hover,
          zipfile.ZipFile(folder/"Vortex-Engineering-Studies.zip") as history):
        source = "helicopter/01-hover/"
        fine = hover.read(source+"response/comparison.json")
        require(fine==history.read("winner47/finer/response/comparison.json"),
                "Unexpected hover refinement")
        solid = history.read("winner47/response/comparison.json")
        review = z.read("05-results/winner47-review59.json")
        require(json.loads(review)["solid"]==json.loads(solid) and
                json.loads(fine)["elements"]>json.loads(solid)["elements"],
                "Unexpected structural mesh in project review")
        inputs = {"case.json":hover.read(source+"run/case.json"),
                  "blade.katana":hover.read(source+"blade.katana"),
                  "comparison.json":solid,"winner47-review59.json":review}
        rows = json.loads(z.read("06-projects/exchange60.json"))["rows"]
        require(len(rows)==len(inputs) and {r["name"] for r in rows}==inputs.keys(),
                "Different project inventory")
        for row in rows:
            raw = inputs[row["name"]]
            require(len(raw)==row["bytes"] and
                    digest(raw)==row["source_sha256"]==row["retrieved_sha256"],
                    "Document round trip differs from study archives")


def validate(folder=FOLDER, replay=False):
    index = json.loads((folder/"index.json").read_bytes())
    files = index["archives"]
    names = {r["name"] for r in files}
    require(index["schema"]=="vortex.study-index/1" and len(files)==len(names) and
            names=={p.name for p in folder.glob("*.zip")},"Archive inventory differs")
    for entry in files:
        verify(folder/entry["name"],entry)
    with zipfile.ZipFile(folder/LATEST) as z:
        def load(name):
            return json.loads(z.read(name))
        total,common = recompute(load("02-test/APC/campaign.json"))
        for case in load("05-results/rotor-comparison.json")["reviews"]:
            require(case["inputs_sha256"]==case["solid"]["inputs_sha256"] and
                    case["rpm"]==case["solid"]["aero_rpm"],"Unmatched structural review")
        check_transfer(folder,z)
        fpv = load("01-flow/FPV/report.json")["rows"]
        require(len(fpv)==8 and all((r["status"]!="eligible" and r["reversed_strips"]>0)
                if r["model"]=="station" else r["reversed_strips"]==0 for r in fpv),
                "Unexpected FPV screening outcome")
        hover = list(csv.DictReader(io.StringIO(z.read("02-test/hover/hover61.csv").decode())))
        require(len(hover)==3,"Missing hover cases")
        if replay:
            from vortex.case import Case
            from vortex.solver import Run
            base = Case.parse(load("02-test/hover/hover.json"))
            for row in hover:
                pitch = float(row["pitch_deg"])
                run = Run(replace(base,collective_deg=pitch)).solve()["summary"]
                require(run["converged"] and math.isclose(run["CT"],float(row["computed_CT"]),rel_tol=1e-6),
                        f"Hover replay outside numerical tolerance at {pitch} deg")
                print(f'{pitch:g} deg   CT {run["CT"]:.8f}   measured {row["measured_CT"]}')
    print(f"{len(files)} archives, {sum(r['entries'] for r in files)} entries, {common}/{total} paired APC points")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true",help="also run three NASA hover comparisons")
    validate(replay=parser.parse_args().replay)
