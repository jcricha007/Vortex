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

from tools.check_refinement import verify as verify_refinement
from tools.check_envelope import verify as verify_envelope
from tools.check_loading import verify as verify_loading
from tools.check_rotating import verify as verify_rotating
from tools.check_engineering import verify as verify_engineering

FOLDER = Path(__file__).resolve().parents[1]/"validation"
LATEST = "Vortex-0.5.10-Studies.zip"
PERFORMANCE = "Vortex-0.5.11-Studies.zip"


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


def check_shaft(points, scores, original):
    """Check all reported signed errors against the two original model runs."""
    controls = {(r["table"],str(r["sample"]),r["model"]):r for r in original["rows"]
                if r["quantity"]=="prop_CP"}
    matched = {}
    for row in points:
        key = row["table"],row["sample"]
        group = matched.setdefault(key,{})
        model = row["model"]
        require(model not in group,"Duplicate shaft observation")
        group[model] = row
        control = controls[(*key,"camber")]
        require(all(float(row[k])==control[v] for k,v in
                    (("rpm","rpm"),("J","J"),("measured_CP","measured"))),"Different shaft observation")
        if model!="computed":
            ref = controls[(*key,model)]
            require(row["status"]==ref["status"] and
                    (float(row["computed_CP"]) if row["computed_CP"] else None)==ref["predicted"],
                    "Different shaft control")
        if row["computed_CP"]:
            n = float(row["rpm"])/60
            scale = 1.225*n**3*.254**5
            for field, factor in (("shaft_W",scale),("signed_Nm",scale/(2*math.pi*n)),
                                  ("prop_CQ",1/(2*math.pi))):
                err = (float(row["computed_CP"])-float(row["measured_CP"]))*factor
                require(math.isclose(err,float(row["error_"+field]),abs_tol=1e-10),"Different shaft residual")
    models = {"generic","camber","computed"}
    require(len(matched)==129 and all(set(g)==models for g in matched.values()),"Incomplete shaft study")
    for group in matched.values():
        expected = all(r["status"]=="compared" for r in group.values())
        require(all(r["common"]==str(expected) for r in group.values()),"Mismatched common shaft rows")
    for model in models:
        common = [g[model] for g in matched.values() if g[model]["common"]=="True"]
        s, = [r for r in scores if r["group"]=="common" and r["model"]==model]
        require(len(common)==int(s["count"])==11,"Different common shaft count")
        for key in ("signed_Nm","shaft_W","prop_CQ"):
            mae = statistics.mean(abs(float(r["error_"+key])) for r in common)
            require(math.isclose(mae,float(s["mae_"+key])),"Different shaft MAE")


def check_performance(folder,original,replay):
    with zipfile.ZipFile(folder/PERFORMANCE) as z:
        def read(name):
            return json.loads(z.read(name))
        def rows(name):
            return list(csv.DictReader(io.StringIO(z.read(name).decode())))
        checks = read("01-sections/section-checks.json")
        require(sum(r["holdouts_summary"]["samples"] for r in checks)==104 and
                sum(r["katana_checks"] for r in checks)==429 and
                all(r["max_delta"]<1e-12 and r["re_levels"]<=32 for r in checks),"Section study differs")
        times = read("01-sections/fpv-lookup.json")
        a,b = (times["summaries"][k] for k in ("fixed","general"))
        require(all(math.isclose(a[k],b[k],rel_tol=1e-12) for k in
                    ("steps","thrust_N","shaft_power_W")),"FPV lookup changed")
        points = rows("02-shaft/points.csv")
        check_shaft(points,rows("02-shaft/scores.csv"),original)
        test = read("03-stiffness/test.json")
        require(not test["statistics"] and all(r["measured"] is None and r["status"]=="prediction"
                for r in test["rows"]) and digest(z.read("03-stiffness/readings.csv"))==test["readings_sha256"],
                "KATANA predictions must stay distinct from measurements")
        gaps = read("04-coaxial/grid12.json")
        require(len(gaps["rows"])==12 and gaps["solves"]==15,"Interaction matrix changed")
        for r in gaps["rows"]:
            pair = [s for s in gaps["stages"] if all(s[k]==r[k] for k in ("relative_rotation","spacing_R"))]
            require(len(pair)==2 and math.isclose(sum(s["rotation"]*s["rpm"]*math.pi*s["torque_Nm"]/30
                    for s in pair),r["power_W"]) and math.isclose(r["thrust_ratio"],r["thrust_N"]/
                    sum(s["isolated_thrust_N"] for s in pair)),"Different stage balances")
        summary = rows("04-coaxial/summary.csv")
        finest = [r for r in summary if r["cells_per_radius"]=="40"]
        require(len(summary)==19 and {r["max_steps"] for r in finest}=={"9500","10000"} and
                all(r["pair_status"]=="eligible" and r["upper_status"]==r["lower_status"]=="unsettled"
                    for r in finest),"Missing isolated step-limit results")
        for r in summary:
            require(r["status"]=="eligible" or not (r["thrust_ratio"] or r["power_ratio"]),
                    "Unscreened coaxial result")
        if replay:
            from vortex.case import Case
            from vortex.interaction import study
            from vortex.propbench import compare
            from tools.stiffness_study import checks as static
            result = static()
            for k in ("glass","blades"):
                for a,b in zip(read("03-stiffness/references.json")[k],result[k],strict=True):
                    require(math.isclose(a["computed_mm"],b["computed_mm"],rel_tol=1e-6),"Blade replay changed")
            trial = read("04-coaxial/grid8.json")
            r = study(Case.parse(trial["case"]))["rows"][0]
            require(r["status"]=="eligible" and all(math.isclose(r[k],trial["rows"][0][k],rel_tol=1e-6)
                    for k in ("upper_CT","lower_CT","thrust_ratio","power_ratio")),"Coaxial replay changed")
            c = Case.parse(read("02-shaft/apc-case.json"))
            static_point = next(p for p in points if "static" in p["table"] and p["model"]=="computed")
            records = [r for r in rows("02-shaft/computed-residuals.csv") if
                       r["table"]==static_point["table"] and r["sample"]==static_point["sample"]]
            record = {p["quantity"]:p["measured"] for p in records}
            text = f"RPM CT CP\n{static_point['rpm']} {record['prop_CT']} {record['prop_CP']}"
            cp = compare(c,text,static_point["table"])["rows"][1]
            require(cp["status"]=="compared" and math.isclose(cp["predicted"],
                    float(static_point["computed_CP"]),rel_tol=1e-6),"Static APC replay changed")
            print("Replayed static APC power, glass cantilever, ECN blade gauges and 8-cell coaxial controls")


def validate(folder=FOLDER, replay=False):
    index = json.loads((folder/"index.json").read_bytes())
    files = index["archives"]
    names = {r["name"] for r in files}
    require(index["schema"]=="vortex.study-index/1" and len(files)==len(names) and
            names=={p.name for p in folder.glob("*.zip")},"Archive inventory differs")
    for entry in files:
        verify(folder/entry["name"],entry)
    verify_refinement(folder,replay)
    verify_envelope(folder,replay)
    verify_loading(folder)
    verify_rotating(folder,replay)
    verify_engineering(folder,replay)
    with zipfile.ZipFile(folder/LATEST) as z:
        def load(name):
            return json.loads(z.read(name))
        original = load("02-test/APC/campaign.json")
        total,common = recompute(original)
        check_performance(folder,original,replay)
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
    parser.add_argument("--replay",action="store_true",help="also rerun selected rotor and beam studies")
    validate(replay=parser.parse_args().replay)
