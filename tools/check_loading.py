"""Check reduced DF-01 loads and linear equilibrium using only published records."""
import csv
import hashlib
import io
import json
import math
from zipfile import ZipFile

from tools.check_envelope import ARCHIVE as SOURCE

ARCHIVE = "Vortex-0.5.14-Studies.zip"
KEYS = ("radial_N","tangential_N","axial_N","torsion_Nm","flap_Nm","edge_Nm")


def require(ok,message):
    if not ok:
        raise ValueError(message)


def close(a,b,label):
    require(math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=1.e-9,abs_tol=1.e-9),label)


def check_static(s,blade):
    require(s["case_sha256"]==blade["case_sha256"] and s["free_dofs"]==3*(blade["nodes"]-blade["fixed"]),
            "Mismatched static result")
    require(0<=s["residual"]<=1.e-5 and 1<=s["iterations"]<=3,"Unconverged solid")
    energy,work = s["strain_energy_J"],s["half_work_J"]
    error = abs(energy-work)/max(1.e-12,abs(work))
    require(energy>0 and error<=1.e-6,"Solid energy")
    close(error,s["relative_energy_error"],"Stored energy error")
    close(math.hypot(*s["displacement_m"]),s["max_displacement_m"],"Peak displacement")
    require(s["span_m"]>0,"Invalid span")
    fraction = s["max_displacement_m"]/s["span_m"]
    close(fraction,s["peak_over_span"],"Peak fraction")
    require(s["review_large_motion"] is (fraction>.05),"Large-motion flag")
    require(len(s["applied"])==len(s["reactions"])==6,"Incomplete resultants")
    residuals = []
    for a,r in zip(s["applied"],s["reactions"]):
        residuals.append(abs(a+r))
        require(abs(a+r)<=1.e-6*max(1.,abs(a)),"Clamp reaction")
    close(max(residuals[:3]),s["force_error_N"],"Clamp force error")
    close(max(residuals[3:]),s["moment_error_Nm"],"Clamp moment error")


def components(r,shaft):
    # Independent global-to-local shift to the CAD root on the shaft's radial line.
    x,y,z = r["root_m"]
    radius = math.hypot(x,y)
    require(z==0 and radius>0 and len(shaft)==6,"Invalid blade frame")
    c,s = x/radius,y/radius
    fx,fy,fz,mx,my,mz = shaft
    return (c*fx+s*fy,-s*fx+c*fy,fz,c*mx+s*my,-s*mx+c*my+radius*fz,mz-x*fy+y*fx)


def vector(b):
    return b["balance"]["applied_force_N"]+b["balance"]["applied_moment_Nm"]


def check_blade(r,b,old,read,s,omega,rows,sections):
    for key in ("mesh_sha256","body_index","nodes","elements","root","fixed"):
        require(old[key]==b[key],"Blade geometry changed")
    require(read["aero_case_sha256"]==old["case_sha256"] and read["combined_case_sha256"]==b["case_sha256"]
            and read["mesh_sha256"]==b["mesh_sha256"] and read["nodes"]==b["nodes"]
            and read["fixed"]==b["fixed"] and 0<=read["max_nodal_difference_N"]<=1.e-11,"Nodal readback")
    require(r["density_kg_m3"]==1600 and r["mass_kg"]>0 and r["polar_inertia_kg_m2"]>0,"Mass model")
    close(read["mass_kg"],r["mass_kg"],"Reintegrated mass")
    close(1600*read["volume_m3"],r["mass_kg"],"Mass and volume")
    check_static(s,b)
    m = r["mass_kg"]
    x,y,_ = r["centroid_m"]
    spin = read["centrifugal"]
    for i,target in ((0,x*m*omega**2),(1,y*m*omega**2),(2,0.),(5,0.)):
        close(spin[i],target,"Centrifugal force or torque")
    close(components(r,spin)[0]/m,r["centrifugal_radial_N_per_kg"],"Centrifugal scaling")
    aero,net = vector(old),vector(b)
    for i in range(6):
        close(aero[i]+spin[i],net[i],"Duplicate or missing load")
        close(s["applied"][i],net[i],"Static input")
    parts = {"centrifugal":spin,"spin_acceleration":[0.]*6,"gravity_and_hub_acceleration":[0.]*6,
             "aerodynamic":aero,"combined":net}
    require(len(rows)==5 and {row["component"] for row in rows}==set(parts),"Root load table")
    for row in rows:
        key = row["component"]
        report = r["combined"] if key=="combined" else r["components"][key]
        for field,target in zip(KEYS,components(r,parts[key])):
            close(report[field],target,"Root load")
            close(float(row[field]),target,"Root CSV")
        for k in ("mass_kg","density_kg_m3","polar_inertia_kg_m2","centrifugal_radial_N_per_kg"):
            close(float(row[k]),r[k],"Root basis")
    require(len(sections)==21,"Incomplete section report")
    for j,row in enumerate(sections):
        close(float(row["span_fraction"]),j/20,"Station")
        close(float(row["radius_m"]),math.hypot(*r["root_m"])+s["span_m"]*j/20,"Station radius")
        for k in KEYS:
            require(math.isfinite(float(row[k])),"Invalid section load")
            if j in (0,20):
                close(float(row[k]),r["combined"][k] if j==0 else 0.,"Section endpoint")


def verify(folder):
    with ZipFile(folder/ARCHIVE) as z, ZipFile(folder/SOURCE) as original:
        for tag,n in (("Straight",2),("Swept",2),("Tail-2B",2),("Tail-3B",3)):
            def data(name):
                return z.read(tag+"/"+name)
            def table(name):
                return list(csv.DictReader(io.StringIO(data(name).decode())))
            prior = json.loads(original.read("05-transfer/"+tag+"/rotor.json"))
            rotor = json.loads(data("rotor.json"))
            stat = json.loads(data("static.json"))
            read = json.loads(data("readback.json"))
            require(hashlib.sha256(data("rotor.json")).hexdigest()==stat["rotor_sha256"],"Stale solid results")
            require(rotor["schema"]=="vortex.rotor-transfer/2" and stat["schema"]=="vortex.rotor-static/1"
                    and rotor["step_sha256"]==prior["step_sha256"] and rotor["aerodynamic_balance"]==prior["balance"]
                    and all(rotor["source"][k]==v for k,v in prior["source"].items()),"Changed aerodynamic source")
            load = rotor["loading"]
            require(load["gravity_m_s2"]==load["hub_acceleration_m_s2"]==[0,0,0]
                    and load["angular_accel_z_rad_s2"]==0 and rotor["body_density_kg_m3"]==1600
                    and rotor["young_pa"]==70.e9 and rotor["poisson"]==.3,"Unexpected screening assumptions")
            omega = rotor["source"]["rpm"]*math.pi/30
            close(omega,load["omega_rad_s"],"Rotation")
            rows,sections = table("root-loads.csv"),table("sections.csv")
            require(len(rows)==n*5 and len(sections)==n*21,"Table size")
            groups = (load["roots"],rotor["blades"],prior["blades"],read,stat["blades"])
            for group in groups:
                require([b["blade"] for b in group]==list(range(1,n+1)),"Missing or repeated blade")
            for i,items in enumerate(zip(*groups),1):
                check_blade(*items,omega,[r for r in rows if int(r["blade"])==i],
                            [r for r in sections if int(r["blade"])==i])
            for key in ("mass_kg","polar_inertia_kg_m2"):
                close(sum(r[key] for r in load["roots"]),load[key],"Assembled mass properties")
            for i in range(6):
                total = sum(vector(b)[i] for b in rotor["blades"])
                close(total,load["applied"][i],"Net shaft load")
                close(total,load["expected"][i],"Expected shaft load")
            close(load["applied"][2],rotor["source"]["thrust_N"],"Net thrust")
            close(load["applied"][5],-rotor["source"]["torque_Nm"],"Shaft torque")
    print("Verified nine combined blade loads, 189 radial cuts and nine static equilibrium records")
