"""Recompute cross-grid decisions and numerical balances without importing a solver."""
import csv
import io
import json
import math
import zipfile

from vortex.map_review import reconcile

ARCHIVE = "Vortex-0.5.13-Studies.zip"
TAGS = ("Straight","Swept","Tail-2B","Tail-3B")


def require(ok,message):
    if not ok:
        raise ValueError("DF-01 study check failed. "+message)


def near(a,b):
    return math.isclose(a,b,rel_tol=1.e-9,abs_tol=1.e-10)


def check_strips(summary,queries):
    require(len(queries)==summary["queries"]==summary["covered"] and
            all(q["covered"] and q["Re"]>0 for q in queries),"Incomplete strip coverage")
    require(near(sum(q["dT_N"] for q in queries),summary["thrust_N"]) and
            near(sum(q["dQ_Nm"] for q in queries)*math.tau*summary["rpm"]/60,summary["power_W"]),
            "Strip loads differ from rotor loads")
    for mode in ("fine","coarse"):
        for key in ("Cl","Cd","confidence"):
            error = sum(abs(q[key+"_"+mode]-q[key+"_direct"]) for q in queries)/len(queries)
            require(near(error,summary[key+"_mae_"+mode]),"Interpolation error differs")
    failed = sum(min(q["confidence_direct"],q["confidence_fine"])<.8 for q in queries)
    require(failed==summary["review_strips"],"Strip confidence count differs")


def check_stages(trials):
    keys = {(n,d,v) for n in (19,38,57) for d in (10,40) for v in
            ("nominal","offset-0.5","offset+0.5","computed","diffusion0.5","diffusion2","root0.18","root0.24")
            if n<57 or not v.startswith(("diffusion","root"))}
    for t in trials:
        r,s = t["row"],t["starts"]
        key = r["cells"],r["min_travel_R"],r["variant"]
        require(key in keys and near(r["spacing_R"],.08/.38) and
                r["tolerance_pct"]==s["tolerance_pct"]==.3,"Changed coaxial matrix")
        keys.remove(key)
        a,b = t["history"][-1],s["uniform_history"][-1]
        require(a["step"]==r["warm_steps"] and b["step"]==r["cold_steps"],"Stale history")
        if s["uniform_status"]=="eligible" and s["stages"]:
            diff = max(100*abs(a[k]-b[k])/abs(b[k]) for k in ("T1_N","Q1_Nm","T2_N","Q2_Nm"))
            require(near(diff,r["max_difference_pct"]) and near(diff,s["maximum_pct"]),"Start difference")
            ok = diff<=.3
        else:
            require(r["max_difference_pct"] is None and s["maximum_pct"] is None,"Invalid start comparison")
            ok = False
        require(ok==s["passed"]==(r["status"]=="eligible"),"Coaxial status")
        if ok:
            require(t["initialization"]["used"] and min(a["travel_R"],b["travel_R"])>=key[1],
                    "Insufficient flow travel")
        for i,(stage,ref) in enumerate((("upper",.0059),("lower",.0038)),1):
            bias = r[stage+"_bias_pct"]
            if ok and r["root"]==.21:
                require(near(bias,100*(r[stage+"_uniform_CT"]/ref-1)),"Stage bias")
            else:
                require(bias is None,"Unmatched stage bias must be withheld")
            require(near(a[f"T{i}_N"]/b[f"T{i}_N"],r[stage+"_seeded_CT"]/r[stage+"_uniform_CT"]),
                    "Coaxial thrust coefficients")
    require(not keys,"Missing coaxial trials")


def check_transfer(doc,base,review):
    point = base["rows"][4]
    require(all(doc["source"].get(k)==point[k] for k in
                ("point","pose","hash","case_sha256","thrust_N","torque_Nm","rpm","collective_deg","status"))
            and review["rows"][4]["status"]=="eligible","Unmatched transfer")
    n = base["blade_count"]
    bodies = doc["blades"]
    require(len(bodies)==len({b["body_index"] for b in bodies})==n and
            {b["blade"] for b in bodies}==set(range(1,n+1)),"Incomplete rotor")
    net = [0.]*6
    for body in bodies:
        require(abs(body["volume_error_pct"])<=2 and body["loaded"]>0 and body["fixed"]>0,"Blade mesh")
        balance = body["balance"]
        for i,k in enumerate(("force_N","moment_Nm")):
            for j,(src,target) in enumerate(zip(balance["source_"+k],balance["applied_"+k],strict=True)):
                require(near(src,target),"Blade resultant")
                net[3*i+j]+=target
    expected = [0.,0.,point["thrust_N"],0.,0.,-point["torque_Nm"]]
    for recorded in (net,doc["balance"]["expected"],doc["balance"]["resultant"]):
        require(all(near(a,b) for a,b in zip(recorded,expected,strict=True)),"Rotor balance")


def check_flags(flags,req,frames):
    rows = {(m["cells_per_radius"],m["tip_subdivisions"],r["rpm"]):r
            for m in frames for r in m["rows"] if r["collective_deg"]==12}
    require(len(rows)==9 and sum(r["review_strips"] for r in rows.values())==len(flags),"Flag count")
    sections = req["sections"]
    for f in flags:
        row = rows[int(f["cells"]),int(f["tip"]),float(f["rpm"])]
        require(min(float(f["direct"]),float(f["interpolated"]))<.8 and row["status"]=="review" and
                row["pose"]==req["pose_hash"] and sections[0]["radius"]<=float(f["r_R"])<=sections[-1]["radius"],
                "Incorrect station request")
        for k,field in (("Re","requested_Re"),("alpha_deg","requested_alpha_deg")):
            require(min(req[field])<=float(f[k])<=max(req[field]),"Request misses a flagged query")


def verify(folder,replay=False):
    with zipfile.ZipFile(folder/ARCHIVE) as z:
        def load(path):
            return json.loads(z.read(path))

        def read_csv(path):
            return list(csv.DictReader(io.StringIO(z.read(path).decode())))

        check_stages(load("01-coaxial/trials.json"))
        samples = load("03-tip/samples.json")
        require(len(samples)==16 and {(s["row"]["rotor"],s["row"]["tip_divisions"]) for s in samples}
                =={(tag,n) for tag in TAGS for n in (1,2,4,8)},"Tip study matrix")
        for sample in samples:
            r = sample["row"]
            check_strips(r,sample["queries"])
            require(len(set(sample["active"]))==r["used_stations"]<=r["stations"],"Station count")
        trials = load("04-maps/trials.json")
        conditions = set()
        for tag,frames in trials.items():
            prefix = "04-maps/"+tag+"/"
            retry = []
            if tag.startswith("Tail"):
                retry = [load(prefix+"retry.json")]
                history = load(prefix+"history.json")
                require(int(history["initial"][-1]["step"])==15000 and
                        int(history["repeat"][-1]["step"])==retry[0]["rows"][0]["steps"],"Retry history")
                req = load(prefix+"targets.json")
                check_flags(read_csv(prefix+"flags.csv"),req,frames)
                conditions.update((s["normalized_sha256"],re,a) for s in req["sections"]
                                  for re in req["requested_Re"] for a in req["requested_alpha_deg"])
                low = load("02-low-re/"+tag+"/low-re.json")
                require(len(low["trials"])==4 and len(low["reference"])==28 and
                        low["geometry"]==frames[0]["geometry"],"Low-Re study")
                for t in low["trials"]:
                    check_strips(t["summary"],t["queries"])
                for ref in low["reference"]:
                    require(near(ref["predicted"]-ref["measured"],ref["error"]) if ref["confidence"]>=.8
                            else ref["error"] is None,"Reference residual")
            checked = reconcile(frames,retry)
            require(checked==load(prefix+"map.json") and len(checked["rows"])==9 and
                    sum(len(m["rows"]) for m in frames)==27,"Operating map changed")
            held = {(rpm,12) for rpm in checked["speeds"]} if tag.startswith("Tail") else {(400,8),(500,8)}
            if tag=="Tail-3B":
                held.add((2400,6))
            require({(r["rpm"],r["collective_deg"]) for r in checked["rows"]
                     if r["status"]!="eligible"}==held,"Unexpected holds")
            for m in frames+retry:
                for p in m["rows"]:
                    require(near(p["torque_Nm"]*math.tau*p["rpm"]/60,p["power_W"]),"Shaft power")
                    require((p["min_axial_m_s"]<0)==(p["reversed_strips"]>0)
                            and p["limited_strips"]==p["queries"]-p["covered"],"Flow limits")
            check_transfer(load("05-transfer/"+tag+"/rotor.json"),frames[0],checked)
        extra = load("04-maps/follow-up.json")
        wide = [extra[f"Tail-3B-{n}-{s}"] for n,s in ((24,4),(24,8),(38,8))]
        result = reconcile(wide)
        original = trials["Tail-3B"][0]["rows"][0]
        require(result==load("04-maps/Tail-3B-Wide/map.json") and result["alpha_limits"]==[-8,16]
                and result["rows"][0]["status"]=="eligible" and all(
                    m["rows"][0]["pose"]==original["pose"] and m["rows"][0]["hash"]!=original["hash"]
                    and m["rows"][0]["limited_strips"]==0 for m in wide),"Wide polar comparison")
        for tag in TAGS[:2]:
            for cells in (40,48):
                m = extra[f"{tag}-{cells}-8"]
                require(m["cells_per_radius"]==cells and m["tip_subdivisions"]==8 and
                        m["flow_inputs"]["root_cutout"]==.05 and m["speeds"]==[400,500] and
                        m["collectives"]==[8] and len(m["rows"])==2,"Root grid controls")
                for p in m["rows"]:
                    original = next(r for r in trials[tag][0]["rows"] if
                                    r["collective_deg"]==8 and r["rpm"]==p["rpm"])
                    require(p["pose"]==original["pose"] and p["hash"]==original["hash"] and
                            (p["min_axial_m_s"]<0)==(p["reversed_strips"]>0) and
                            (p["min_axial_m_s"]>=0 or p["status"]=="review"),"Root reversal")
        unique = read_csv("04-maps/conditions.csv")
        require(set(trials)==set(TAGS) and len(unique)==len(conditions)==110 and
                {(r["normalized_sha256"],int(r["Re"]),float(r["alpha_deg"])) for r in unique}==conditions,
                "Shared profile conditions")
        print("Checked 40 coaxial comparisons, 8 low-Re trials, 16 tip solves, 108 map runs, "
              "two longer repeats, 11 follow-up runs and nine blade transfers")
        if replay:
            from dataclasses import replace
            from vortex.case import Case
            from vortex.stage_audit import solve
            c = Case.parse(load("01-coaxial/inputs.json")["case"])
            result = solve(("nominal",replace(c,cells_per_radius=19),0.,16,.3,10.))["row"]
            ref = next(t["row"] for t in load("01-coaxial/trials.json") if
                       t["row"]["cells"]==19 and t["row"]["min_travel_R"]==10 and t["row"]["variant"]=="nominal")
            require(result["status"]==ref["status"] and all(near(result[k],ref[k]) for k in
                    ("upper_seeded_CT","lower_seeded_CT","upper_uniform_CT","lower_uniform_CT")),
                    "Coaxial replay differs")
            print("Replayed 19 cells/R from uniform and coarse initial conditions")
