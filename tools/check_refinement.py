"""Recompute the handoff, interpolation and start checks in the 0.5.12 evidence."""
import csv
import io
import json
import math
import statistics
import zipfile

ARCHIVE = "Vortex-0.5.12-Studies.zip"


def expect(ok,what):
    if not ok:
        raise ValueError("Inconsistent "+what)


def near(a,b):
    if a is None or b is None:
        return a is b
    return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12)


def check_metrics(rows,summary):
    """Recompute the published numbers independently of the polar evaluator."""
    expect(summary["covered"]==summary["queries"]==len(rows) and
           all(r["covered"] and r["Re"]>0 for r in rows),"strip coverage")
    for grid in ("coarse","fine"):
        for key in ("Cl","Cd","confidence"):
            mae = statistics.mean(abs(r[key+"_"+grid]-r[key+"_direct"]) for r in rows)
            expect(near(mae,summary[key+"_mae_"+grid]),"interpolation error")
        missed = sum(r["confidence_"+grid]>=.8>r["confidence_direct"] for r in rows)
        expect(missed==summary["missed_low_"+grid],"confidence misses")
    groups = {"below_10k":[r for r in rows if r["Re"]<10000],
              "below_100k":[r for r in rows if r["Re"]<100000],
              "review":[r for r in rows if min(r["confidence_direct"],r["confidence_fine"])<.8]}
    for label,subset in groups.items():
        expect(len(subset)==summary[label+"_strips"],"strip count")
        for k in ("dT_N","dQ_Nm"):
            share = math.fsum(abs(r[k]) for r in subset)/math.fsum(abs(r[k]) for r in rows)
            expect(near(share,summary[label+"_"+k+"_share"]),"strip load fraction")


def check_rotors(screen):
    labels = {"Straight","Swept","Tail-2B","Tail-3B"}
    keys = {(r["rotor"],r["cells_per_radius"]) for r in screen}
    expect(len(screen)==8 and keys=={(s,n) for s in labels for n in (12,24)},"screening matrix")
    for trial in screen:
        tail = trial["rotor"].startswith("Tail")
        summary = trial["summary"]
        expect((summary["rpm"],summary["collective_deg"],summary["axial_m_s"])==
               ((3000,9,0) if tail else (500,6,0)),"screening controls")
        rows = trial["queries"]
        expect(trial["refined_levels"][::4]==trial["original_levels"] and
               len(trial["refined_levels"])==21,"Reynolds levels")
        expect(near(sum(r["dT_N"] for r in rows),summary["thrust_N"]) and
               near(sum(r["dQ_Nm"] for r in rows)*summary["rpm"]*math.pi/30,summary["power_W"]),
               "integrated loads")
        check_metrics(rows,summary)
        expect(summary["status"]=="eligible" and summary["review_strips"]==0,"screening eligibility")


def check_interaction(report):
    row, = report["rows"]
    expect(report["solves"]==6 and report["coarse_solves"]==3 and
           [t["role"] for t in report["trials"]]==["upper","lower","pair"],"start inventory")
    expect(report["start_tolerance_pct"]==.3,"start threshold")
    accepted = True
    for t in report["trials"]:
        check = t["start_check"]
        expect(t["initialization"]["used"] and t["initialization"]["cells_per_radius"]==report["seed_cells"]
               and check["uniform_status"]=="eligible","coarse or uniform status")
        histories = t["history"],check["uniform_history"]
        for path in histories:
            expect(path[0]["step"]==0 and path[0]["travel_R"]==0 and len(path)>=4 and
                   all(s["travel_R"]>=10 and s["load_change"]<.001 and s["field_change"]<.003
                       for s in path[-3:]),"target convergence")
        a,b = (h[-1] for h in histories)
        differences = [100*abs(a[k]-b[k])/abs(b[k]) for k in ("T1_N","Q1_Nm","T2_N","Q2_Nm")
                       if k in a]
        maximum = max(differences)
        ok = maximum<=report["start_tolerance_pct"]
        expect(near(maximum,check["maximum_pct"]) and near(maximum,row[t["role"]+"_start_delta_pct"])
               and ok==check["passed"],"start residual")
        accepted &= ok
    expect(accepted==(row["status"]=="eligible"),"start decision")
    if accepted:
        upper,lower,pair = [t["history"][-1] for t in report["trials"]]
        expect(near(row["thrust_ratio"],pair["thrust_N"]/(upper["thrust_N"]+lower["thrust_N"])) and
               near(row["power_ratio"],(pair["Q1_Nm"]-pair["Q2_Nm"])/(upper["Q1_Nm"]-lower["Q1_Nm"])),
               "coaxial ratios")
    else:
        expect(all(row[k] is None for k in ("thrust_ratio","power_ratio","upper_error_pct","lower_error_pct")),
               "withheld ratios")


def check_coaxial_table(rows,reports):
    expected = {(n,start) for n,r in reports.items()
                for start in (("uniform","seeded") if r["seed_cells"] else ("uniform",))}
    expect(len(rows)==len(expected),"coaxial summary size")
    for row in rows:
        n,start = int(row["cells_per_radius"]),row["start"]
        expect((n,start) in expected,"coaxial summary key")
        expected.remove((n,start))
        report = reports[n]
        result, = report["rows"]
        def last(trial):
            if start=="uniform" and report["seed_cells"]:
                return trial["start_check"]["uniform_history"][-1]
            return trial["history"][-1]
        u,l,p = map(last,report["trials"])
        offset = n*report["case"]["secondary"]["spacing_R"]
        expect(near(float(row["lower_offset_cells"]),abs(offset-round(offset))) and
               all(int(row[key+"_steps"])==entry["step"] for key,entry in
                   zip(("upper","lower","pair"),(u,l,p))),"grid alignment or step count")
        reference = 1.225*math.pi*.38**2*(3100*math.pi/30*.38)**2
        a,b = p["T1_N"]/reference,p["T2_N"]/reference
        expect(near(float(row["upper_CT"]),a) and near(float(row["lower_CT"]),b),"stage thrust")
        expect(row["status"]==result["status"]==("review" if n==10 else "eligible"),"grid status")
        values = dict(upper_bias_pct=100*(a/.0059-1),lower_bias_pct=100*(b/.0038-1),
                      total_bias_pct=100*((a+b)/.0097-1),
                      thrust_ratio=p["thrust_N"]/(u["thrust_N"]+l["thrust_N"]),
                      power_ratio=(p["Q1_Nm"]-p["Q2_Nm"])/(u["Q1_Nm"]-l["Q1_Nm"]))
        for k,v in values.items():
            expect(near(float(row[k]),v) if n!=10 else not row[k],"coaxial summary comparison")


def check_parity(rows,report):
    loads = {}
    for trial in report["trials"]:
        for start,end in (("uniform",trial["start_check"]["uniform_history"][-1]),
                          ("seeded",trial["history"][-1])):
            for k in ("T1_N","Q1_Nm","T2_N","Q2_Nm"):
                if k in end:
                    loads[trial["role"],start,k] = end["step"],end[k]
    for r in rows:
        key = r["solve"],r["start"],r["quantity"]
        expect(key in loads,"solver parity key")
        step,load = loads.pop(key)
        a,b = float(r["numpy"]),float(r["accelerated"])
        expect(int(r["step"])==step and near(b,load) and near(a,b) and near(b-a,float(r["difference"])),
               "solver parity")
    expect(not loads,"missing solver comparison")


def verify(folder,replay=False):
    with zipfile.ZipFile(folder/ARCHIVE) as z:
        def read(name):
            return json.loads(z.read(name))
        def table(name):
            return list(csv.DictReader(io.StringIO(z.read(name).decode())))
        receipt = read("01-handoff/checks.json")
        expect(receipt["native_checked"] and receipt["checked_files"]==327 and len(receipt["cases"])==4 and
               sum(c["effective_profiles"] for c in receipt["cases"])==48,"handoff")
        screen = read("02-reynolds/screens.json")
        check_rotors(screen)
        originals = {c["name"]:c for c in receipt["cases"]}
        for run in screen:
            fixture = originals["DF-01-"+run["rotor"]]
            expect(run["source_geometry"]==fixture["geometry_hash"] and
                   run["screen_pose"]!=fixture["cad_pose_hash"],"geometry or pose")
        all_strips = [r for t in screen for r in t["queries"]]
        expect(len(all_strips)==136,"pooled strip count")
        check_metrics(all_strips,read("02-reynolds/pooled.json"))
        reports = {n:read(f"03-coaxial/grid{n}.json") for n in (10,19,38,40)}
        for cells,report in reports.items():
            expect(report["case"]["cells_per_radius"]==cells,"grid resolution")
            expect(report["seed_cells"]=={10:8,40:16}.get(cells),"starting resolution")
            if report["seed_cells"]:
                check_interaction(report)
        check_coaxial_table(table("03-coaxial/summary.csv"),reports)
        check_parity(table("04-performance/settled.csv"),reports[40])
        perf = read("04-performance/steps.json")
        expect(max(perf["max_abs_difference"].values())<1.e-8,"accelerated fields")
        expect(perf["native"] and perf["fast_transform"] and
               near(perf["wall_ratio"],perf["median_seconds"]["numpy"]/perf["median_seconds"]["selected"]),
               "backend comparison")
        for label,value in perf["median_seconds"].items():
            times = [s["wall_s"] for s in perf["samples"] if s["backend"]==label]
            expect(len(times)==perf["repeats"] and near(value,statistics.median(times)),"timing")
        if replay:
            from vortex.case import Case
            from vortex.interaction import study
            ref = reports[10]
            test = study(Case.parse(ref["case"]),seed_cells=ref["seed_cells"],
                         start_tolerance_pct=ref["start_tolerance_pct"])
            check_interaction(test)
            expect(test["rows"][0]["status"]==ref["rows"][0]["status"]=="review","start sensitivity replay")
            print("Replayed the 10-cell initialization sensitivity check")
