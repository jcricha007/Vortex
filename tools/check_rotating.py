"""Cross-check reduced rotating studies without importing the simulation stack."""
import json
import math
from zipfile import ZipFile

from tools.check_loading import ARCHIVE as BASE,close,require

ARCHIVE = "Vortex-0.5.15-Studies.zip"


def check_mesh(doc):
    require(doc["mesh_status"]=="settled" and doc["measurement_status"]=="unmeasured",
            "Unexpected DF-01 measurement or mesh status")
    levels = doc["levels"]
    require([level["divisions"] for level in levels]==[32,64,128,256],"Missing refinement")
    for a,b in zip(levels,levels[1:]):
        d = b["change"]
        require(b["elements"]>a["elements"] and 0<=b["residual_Nm"]<=1.e-9,"Mesh or equilibrium")
        close(d["pull_fraction"],abs(a["radial_N"]/b["radial_N"]-1),"Pull convergence")
        ok = all(0<=d[k]<=limit for k,limit in (("pull_fraction",.001),("displacement_fraction",.005),
                                                ("pitch_delta_deg",.01),("joint_delta_deg",.01)))
        require(d["passed"] is ok,"Refinement flag")
    require(all(l["change"]["passed"] for l in levels[-2:]),"Unsettled mesh")
    off,on = doc["stationary"],doc["rotating"]
    close(on["peak_over_span"],levels[-1]["peak_over_span"],"Peak motion")
    close(on["root_force_N"][0],levels[-1]["radial_N"],"Radial force")
    close(off["mass_kg"],on["mass_kg"],"Mass changed with speed")
    close(off["root_force_N"][2],on["root_force_N"][2],"Changed fixed air load")
    require(off["rpm"]==0 and 0<on["peak_over_span"]<off["peak_over_span"],"Fixed-load controls")


def check_coupled(row,source):
    require(row["status"]=="screen" and not row["reasons"] and row["flow"]["converged"] is True,
            "Unresolved coupled trial")
    require(row["rotation"]==1 and row["blade_count"]==len(source["blades"]),"Rotor setup")
    for key,prefix in (("thrust_N","rigid_thrust_N"),("torque_Nm","rigid_torque_Nm")):
        close(row[prefix],source["source"][key],"Rigid control")
    checks = row["checkpoints"]
    require(len(checks)==3 and checks[-1]["step"]==row["flow"]["steps"],"Missing coupled checkpoints")
    for c in checks:
        error = max(c["orientation_residual_deg"],math.degrees(c["position_residual_R"]))
        close(c["twist_residual_deg"],error,"Coupling residual")
        require(c["travel_R"]>=10 and 0<=c["load_change"]<.001 and 0<=c["field_change"]<.003
                and 0<=error<=1.e-4 and 0<=c["structural_residual_Nm"]<=1.e-9,"Unsettled coupled case")
    flow = row["flow"]
    strips = row["strips"]
    require(len(strips)==source["source"]["queries"] and
            all(Re>0 and .8<=conf<=1 and clip is False for _,_,Re,conf,clip in strips),"Strip coverage")
    for i,key in enumerate(("thrust_N","torque_Nm")):
        close(sum(s[i] for s in strips),flow[key],"Coupled strip balance")
        close(checks[-1][key],flow[key],"Final flow state")
    close(flow["torque_Nm"]*source["source"]["rpm"]*math.pi/30,flow["shaft_power_W"],"Shaft power")
    s = row["structure"]
    close(-s["root_force_N"][2]*row["blade_count"],row["recovered_shaft"][0],"Thrust reaction")
    # Shift the reported grip moment from the root axis back to the shaft origin.
    radius = math.hypot(*source["loading"]["roots"][0]["root_m"])
    torque = s["root_moment_Nm"][2]+radius*s["root_force_N"][1]
    close(-torque*row["blade_count"],row["recovered_shaft"][1],"Torque reaction")
    delta = max(abs(a/flow[key]-1) for a,key in zip(row["recovered_shaft"],("thrust_N","torque_Nm")))
    close(delta,row["shaft_error_fraction"],"Recovered shaft discrepancy")
    require(delta<=1.e-4 and s["grip"]["stop_margin_deg"]>0,"Load closure or grip stop")


def verify(folder,replay=False):
    with ZipFile(folder/ARCHIVE) as z,ZipFile(folder/BASE) as earlier:
        for tag in ("Straight","Swept","Tail-2B","Tail-3B"):
            doc = json.loads(z.read(tag+"/comparison.json"))
            base = json.loads(earlier.read(tag+"/rotor.json"))
            require(doc["schema"]=="vortex.rotating-comparison/1" and doc["pose"]==base["source"]["pose"]
                    and doc["inputs_sha256"]["case.json"]==base["source"]["case_sha256"],"Unmatched CAD pose or input")
            require(doc["rigid"]["converged"] and doc["hardware_style"]==("fork" if tag.startswith("Tail") else "tubular"),
                    "Rigid baseline or attachment")
            for key in ("thrust_N","torque_Nm"):
                close(doc["rigid"][key],base["source"][key],"Rigid replay")
            for k in ("solid","laminate","attached"):
                check_mesh(doc["fixed"][k])
            rows = doc["coupled"]
            require([(r["divisions"],r["relaxation"]) for r in rows]==[(64,.55),(128,.55),(64,.35)],
                    "Missing sensitivity comparison")
            for r in rows:
                check_coupled(r,base)
        ref = json.loads(z.read("reference.json"))
        require(ref["calibration"]=="66 pre" and ref["holdout"]=="67 pre" and len(ref["rows"])==12,"Specimen split")
        for r in ref["rows"]:
            close(r["error_pct"],100*(r["predicted_mm"]/r["measured_mm"]-1),"Gauge error")
        if replay:
            from tools.rotating_reference import compare
            for a,b in zip(ref["rows"],compare()["rows"],strict=True):
                close(a["predicted_mm"],b["predicted_mm"],"Static gauge replay")
                close(a["measured_mm"],b["measured_mm"],"Static gauge reference")
    print("Verified 48 structural meshes, 12 coupled runs, four rigid controls and ECN gauge comparisons")
