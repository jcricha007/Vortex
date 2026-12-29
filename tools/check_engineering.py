"""Cross-check the compact rotating engineering archive against the earlier transfers."""
import json
import math
from zipfile import ZipFile

from tools.check_loading import ARCHIVE as LOADS,close,require
from tools.check_rotating import ARCHIVE as BEAM

ARCHIVE = "Vortex-0.5.16-Studies.zip"
TAGS = ("Straight","Swept","Tail-2B","Tail-3B")


def check_solid(r,source):
    require(r["case_sha256"]==source["aero_case_sha256"] and r["nodes"]==source["nodes"]
            and r["blade"]==1 and r["schema"]=="vortex.nlgeom/1","Different solid case")
    require([s["load"] for s in r["steps"]]==["spin","spin+air"],"Sequential loads")
    for s in r["steps"]:
        err = [abs(x+y) for x,y in zip(s["applied"],s["reaction"],strict=True)]
        close(max(err[:3]),s["max_force_error_N"],"Force residual")
        close(max(err[3:]),s["max_moment_error_Nm"],"Moment residual")
        close(math.hypot(*s["displacement_m"]),s["peak_m"],"Displacement magnitude")
        require(len(err)==6 and max(err)<.001 and 0<=s["max_free_error_N"]<.001,"Solid equilibrium")
    close(r["peak_over_span_pct"],100*r["steps"][1]["peak_m"]/r["radial_span_m"],"Span ratio")


def check_contact(row):
    f = row["load_local"]
    a,b = row["face_loads_N"]
    require(abs(b-a-f[2])<.001 and abs(a+b-2*row["settings"]["retained_preload_N"])<.001,
            "Retained clamp load")
    for i in (0,1):
        require(abs(f[i]-row["friction_force_N"][i]-row["bearing_force_N"][i])<.001,"Contact force")
    close(row["pin_resultant_N"],math.hypot(*row["bearing_force_N"]),"Pin force")
    close(row["double_shear_pa"],2*row["pin_resultant_N"]/(math.pi*row["pin_diameter_m"]**2),"Pin shear")
    require(0<=row["sliding_fraction"]<=1 and 0<=row["open_fraction"]<1
            and 0<=row["moment_error_Nm"]<1.e-5,"Contact status")


def check_orders(s):
    grid = s["grid"]
    require(len(grid)==s["steps"]+1 and all(len(row)==s["count"]+1 for row in grid)
            and grid[0][0]==0 and grid[-1][0]==s["max_rpm"] and .8<=s["min_assurance"]<=1,
            "Incomplete or ambiguous Campbell sweep")
    hits = []
    for a,b in zip(grid,grid[1:]):
        require(a[0]<b[0] and min(a[1:]+b[1:])>0,"Invalid Campbell grid")
        for j in range(1,s["count"]+1):
            for order in s["orders"]:
                y = a[j]-order*a[0]/60
                z = b[j]-order*b[0]/60
                if z==0 or y*z<0:
                    hits.append((a[0]+(b[0]-a[0])*y/(y-z),j,order))
    require(len(hits)==len(s["crossings"]),"Missing crossings")
    for (rpm,j,order),row in zip(sorted(hits),s["crossings"]):
        require(row["mode"]==j and row["order"]==order and row["lo_rpm"]<=rpm<=row["hi_rpm"],
                "Order or bracket mismatch")
        close(rpm,row["rpm"],"Order intersection")
        close(rpm*order/60,row["frequency_Hz"],"Crossing frequency")


def check_history(trials):
    a,b,c = trials
    require(a["samples"]*2==b["samples"] and a["retained"]==b["retained"]==4
            and c["retained"]==6 and c["samples"]>b["samples"],"Transient sensitivity runs")
    for r in trials:
        require(r["steps"]==25*r["samples"] and r["status"]=="review" and r["reasons"]
                and 0<r["reversed_steps"]<=r["limited_steps"]<r["steps"],"Missing transient holds")
        for peak in r["peaks"].values():
            require(0<=peak["time_s"]<=r["steps"]*r["dt_s"] and 0<=peak["rpm"]<=r["nominal_rpm"],
                    "Peak outside program")
    for k in ("tip_m","flap_Nm"):
        peak = lambda r: r["peaks"][k]["value"]
        require(abs(peak(a)/peak(b)-1)<.001 and abs(peak(c)/peak(b)-1)<.01,
                "Peak sensitivity outside archived comparison")


def check_strength(r,spec):
    x = r["max_stress"]
    p = spec["allowables"][x["material"]]
    sx,sy,t = [x[k] for k in ("sigma1_pa","sigma2_pa","tau12_pa")]
    close(max(sx/p["Xt_pa"],-sx/p["Xc_pa"],sy/p["Yt_pa"],-sy/p["Yc_pa"],abs(t)/p["S_pa"]),
          x["max_stress"],"Ply maximum stress")
    close(abs(r["interface"]["shear_pa"])/spec["interface_shear_pa"],r["interface"]["ratio"],
          "Interface shear")
    require(r["ply_rows"]>0 and r["interface_rows"]>0 and not r["exceeded"]
            and max(x["max_stress"],r["tsai_wu"]["tsai_wu"],r["interface"]["ratio"])<1,
            "Unexpected first-ply result")


def verify(folder,replay=False):
    with ZipFile(folder/ARCHIVE) as z,ZipFile(folder/LOADS) as loads,ZipFile(folder/BEAM) as beam:
        for tag in TAGS:
            d = json.loads(z.read(tag+"/study.json"))
            old = json.loads(beam.read(tag+"/comparison.json"))
            require(d["pose"]==old["pose"]==d["solid"]["pose"]
                    and d["solid"]["source_case_sha256"]==old["inputs_sha256"]["case.json"],
                    "Unmatched source pose or case")
            check_solid(d["solid"],json.loads(loads.read(tag+"/readback.json"))[0])
            check_strength(d["ply"],json.loads(z.read("inputs/rotating-strengths.json")))
            require([r["settings"]["retained_preload_N"] for r in d["preload"]]==[500,750,1000,1250,1500,2000],
                    "Missing preload sweep")
            for r in [d["coarse_contact"],*d["preload"]]:
                check_contact(r)
                close(math.hypot(*r["load_local"][:3]),
                      math.hypot(*old["coupled"][0]["structure"]["grip"]["pin_force_N"]),"Grip load")
            require([s["steps"] for s in d["dynamics"]]==[24,48],"Missing modal refinement")
            for s in d["dynamics"]:
                check_orders(s)
            check_history(d["transients"])
            if replay:
                from vortex.dynamics import crossings
                for s in d["dynamics"]:
                    rows = [dict(mode=i,rpm=row[0],frequency_Hz=f,assurance=1.)
                            for row in s["grid"] for i,f in enumerate(row[1:],1)]
                    for a,b in zip(crossings(rows,s["orders"]),s["crossings"],strict=True):
                        close(a["rpm"],b["rpm"],"Replayed crossing")
    print("Verified four nonlinear solids, ply screens, 28 contacts, eight Campbell grids and 12 transients")
