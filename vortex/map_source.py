"""Check an isolated hover map against its actual solved point before load transfer."""
import csv
import hashlib
import io
import json
from math import isclose

from .map_review import check_point


def eligible(run,case):
    data = json.loads((run.parent/"map.json").read_bytes())
    points = [r for r in data["rows"] if r["point"]==run.name]
    if data["schema"]!="vortex.hover-map/1" or len(points)!=1 or len(case.stages())!=1:
        raise ValueError("Select an isolated point from a hover map")
    p = points[0]
    if (p["status"]!="eligible" or not case.polar_grid or case.axial_m_s!=0 or
            ("resolutions" in data and (len(data["resolutions"])<2 or
             p.get("resolution_status")!=["eligible"]*len(data["resolutions"])))):
        raise ValueError("Map point needs review")
    check_point(data,p)
    if (any(data[k]!=getattr(case,k) for k in ("rotation","cells_per_radius","tip_subdivisions",
                                               "density_kg_m3","blade_count")) or
            any(p[k]!=getattr(case,k) for k in ("rpm","collective_deg","tip_mach")) or
            p["hash"]!=case.polar_grid["sha256"] or
            "Initial CAD pose "+p["pose"] not in case.source_notes or
            p["case_sha256"]!=hashlib.sha256((run/"case.json").read_bytes()).hexdigest()):
        raise ValueError("Map configuration differs from the solved case")
    solved = json.loads((run/"summary.json").read_bytes())["summary"]
    if (solved["converged"] is not True or p["steps"]!=solved["steps"] or
            any(not isclose(p[k],solved["shaft_power_W" if k=="power_W" else k],rel_tol=1.e-10)
                for k in ("thrust_N","torque_Nm","power_W"))):
        raise ValueError("Map loads or steps differ from the solved point")
    raw = (run/"queries.csv").read_bytes()
    if "queries_sha256" in p and hashlib.sha256(raw).hexdigest()!=p["queries_sha256"]:
        raise ValueError("Section queries have changed since export")
    with (run/"rings.csv").open(encoding="utf8") as f:
        rings = list(csv.DictReader(f))
    queries = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if not len(rings)==len(queries)==p["queries"]==p["covered"]:
        raise ValueError("Incomplete strip coverage")
    for r,q in zip(rings,queries,strict=True):
        if (r["polar_limited"]!="False" or q["covered"]!="True" or not float(r["axial_m_s"])>=0
                or not all(.8<=float(x)<=1 for x in (r["polar_confidence"],q["confidence_fine"],q["confidence_direct"]))
                or any(not isclose(float(r[k]),float(q[col]),rel_tol=0,abs_tol=1.e-12)
                       for k,col in (("polar_confidence","confidence_fine"),("Cl","Cl_fine"),("Cd","Cd_fine")))
                or any(float(r[k])!=float(q["r_R" if k=="r_over_R" else k])
                       for k in ("r_over_R","Re","alpha_deg","dT_N","dQ_Nm"))):
            raise ValueError("Clipped, reversed, unmatched or low-confidence strip")
    return p
