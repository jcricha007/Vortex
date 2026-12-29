"""Require agreement on eligibility across matched hover-map refinements."""
import argparse
from collections import defaultdict
import json
from math import isclose,isfinite,pi
from pathlib import Path

IDENTITY = ("geometry","speeds","limits","blade_count","density_kg_m3","rotation","section_model","flow_inputs")


def check_point(m,r):
    """A signed torque must reproduce shaft power in either rotation direction."""
    if (type(r["rotation"]) is not int or r["rotation"] not in (-1,1) or r["rotation"]!=m["rotation"]
            or r["status"] not in ("eligible","review","unsettled","failed")
            or type(r["steps"]) is not int or not 0<r["steps"]<=m.get("max_steps",20000)
            or not 0<r["tip_mach"]<=.65 or not 0<r["min_Re"]<=r["max_Re"] or not isfinite(r["max_Re"])):
        raise ValueError("Inconsistent operating point or solver metadata")
    if r["status"]!="eligible":
        return
    power = r["rotation"]*r["torque_Nm"]*r["rpm"]*pi/30
    if (not isfinite(power) or not isclose(power,r["power_W"],rel_tol=1.e-10,abs_tol=1.e-12)
            or not r["queries"] or r["queries"]!=r["covered"] or r["review_strips"] or
            r.get("reversed_strips",0) or r.get("limited_strips",0) or r.get("min_axial_m_s",0)<0 or
            any(not isfinite(r[k]) or r[k]<=0 for k in ("thrust_N","power_W")) or
            not isclose(r["thrust_per_kW"],r["thrust_N"]*1000/r["power_W"],rel_tol=1e-10)):
        raise ValueError("Inconsistent point eligibility or shaft power")


def index(m):
    if m.get("schema")!="vortex.hover-map/1" or "resolutions" in m:
        raise ValueError("Choose an original hover map for each resolution")
    speeds,angles = m["speeds"],m["collectives"]
    keys = {(a,s) for a in angles for s in speeds}
    rows = {(r["collective_deg"],r["rpm"]):r for r in m["rows"]}
    if (not keys or len(keys)!=len(speeds)*len(angles) or keys!=set(rows)
            or len(keys)!=len(m["rows"]) or len(keys)>100):
        raise ValueError("Missing or repeated operating points")
    if type(m["cells_per_radius"]) is not int or not 8<=m["cells_per_radius"]<=60 or (
            type(m["tip_subdivisions"]) is not int or m["tip_subdivisions"] not in (1,2,4,8)):
        raise ValueError("Invalid resolution")
    if any(not isfinite(v) for v in speeds+angles) or min(speeds)<=0:
        raise ValueError("Invalid operating controls")
    poses = {}
    for r in rows.values():
        if poses.setdefault(r["collective_deg"],r["pose"])!=r["pose"]:
            raise ValueError("Inconsistent pose at the same collective")
        check_point(m,r)
    if len(set(poses.values()))!=len(angles):
        raise ValueError("Repeated CAD pose")
    return rows


def reconcile(maps,retries=()):
    """Groups of disjoint pitch slices can supply a single refinement level."""
    if not maps:
        raise ValueError("Supply original hover maps")
    base = maps[0]
    groups = defaultdict(dict)
    limits = {}
    for m in maps:
        if (not m.get("flow_inputs") or any(m[k]!=base[k] for k in IDENTITY)
                or m.get("alpha_limits",[-6,16])!=base.get("alpha_limits",[-6,16])):
            raise ValueError("Require matched geometry, speeds, polar model, fluid and hand")
        level = m["cells_per_radius"],m["tip_subdivisions"]
        if groups and level==next(iter(groups)):
            raise ValueError("Supply the complete primary map in one file")
        group = groups[level]
        rows = index(m)
        if set(group)&set(rows):
            raise ValueError("Repeated points on one resolution")
        group.update(rows)
        for key in rows:
            limits[level,key] = m.get("max_steps")
    primary = next(iter(groups.values()))
    if len(groups)<2 or any(group.keys()!=primary.keys() for group in groups.values()):
        raise ValueError("Each resolution needs the complete operating matrix")
    # The first map remains the source of point folders and ANVIL case hashes.
    # A longer supplemental run may only replace an exhausted step budget.
    attempts = []
    seen = set()
    for retry in retries:
        level = retry["cells_per_radius"],retry["tip_subdivisions"]
        if (retry.get("alpha_limits",[-6,16])!=base.get("alpha_limits",[-6,16]) or
                level not in groups or groups[level] is primary or
                any(retry[k]!=base[k] for k in IDENTITY if k!="speeds")):
            raise ValueError("Repeat a matched supplemental grid")
        for key,new in index(retry).items():
            old = groups[level].get(key)
            if (not old or (level,key) in seen or old["status"]!="unsettled" or
                    old["steps"]!=limits[level,key] or
                    any(new[k]!=old[k] for k in ("hash","pose","rotation","model","ncrit")) or
                    not old["steps"]<new["steps"]<=retry["max_steps"]<=20000):
                raise ValueError("Repeat only an unsettled supplemental point with more steps")
            seen.add((level,key))
            attempts.append(dict(cells=level[0],tip=level[1],rpm=key[1],collective_deg=key[0],
                                 previous_case=old["case_sha256"],previous_steps=old["steps"],
                                 case_sha256=new["case_sha256"],steps=new["steps"],status=new["status"]))
            groups[level][key] = new
    levels = [f"{cells} cells/R, {sub} strips" for cells,sub in groups]
    result = []
    for key in sorted(primary):
        r = primary[key]
        cases = [g[key] for g in groups.values()]
        if any(s[k]!=r[k] for s in cases for k in ("pose","hash","rotation","model","ncrit","tip_mach")):
            raise ValueError("Every resolution needs a matching CAD pose, polar, model, Mach and hand")
        failed = [level+" — "+(s["reason"] or s["status"])
                  for level,s in zip(levels,cases,strict=True) if s["status"]!="eligible"]
        row = dict(r,base_status=r["status"],resolution_status=[s["status"] for s in cases])
        if failed:
            for level,s in zip(levels,cases,strict=True):
                if s.get("reversed_strips"):
                    failed.append(f'{level} minimum axial speed {s["min_axial_m_s"]:.4g} m/s at {s["min_axial_r_R"]:.4f} R')
                if s.get("limited_strips"):
                    failed.append(f'{level} incidence {s["min_alpha_deg"]:.3f} to {s["max_alpha_deg"]:.3f} deg')
            row.update(status="review",reason=" | ".join(failed),thrust_per_kW=None)
        for k,name in (("thrust_N","thrust_spread_pct"),("power_W","power_spread_pct")):
            raw = [s[k] for s in cases]
            row[name] = 100*(max(raw)-min(raw))/r[k] if not failed else None
        result.append(row)
    scope = ("All resolutions must pass. Spread is the full range relative to the first resolution. "
             "Loads and strip counts are from the first grid. No grid independence or test accuracy implied.")
    return dict(base,rows=result,collectives=sorted({a for a,_ in primary}),resolutions=levels,retries=attempts,
                scope=base["scope"]+" "+scope)


def main():
    from .output import csv_text

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",type=Path,nargs="+")
    p.add_argument("--retry",type=Path,action="append",default=[])
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    try:
        data = reconcile([json.loads(f.read_bytes()) for f in a.files],
                         [json.loads(f.read_bytes()) for f in a.retry])
        a.out.mkdir(parents=True)
        (a.out/"map.json").write_text(json.dumps(data,allow_nan=False,indent=2),encoding="utf8")
        rows = [dict(r,resolution_status=" | ".join(r["resolution_status"])) for r in data["rows"]]
        (a.out/"map.csv").write_text(csv_text(rows),encoding="utf8",newline="")
        print(sum(r["status"]=="eligible" for r in rows),"of",len(rows),"points eligible")
    except (ValueError,KeyError,TypeError,OSError,ArithmeticError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
