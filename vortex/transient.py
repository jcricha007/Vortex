"""Replay scheduled controls with torque, actuator rate and dynamic inflow limits."""
import argparse
from dataclasses import replace
import json
import math
from pathlib import Path

from .case import Case,number
from .inflow import Axial
from .output import csv_text
from .schedule import select,validate

KEYS = {"inertia_kg_m2","rpm_rate_s","pitch_rate_deg_s","rpm_tau_s","pitch_tau_s",
        "drive_Nm","brake_Nm","step_s"}


def inputs(report):
    if report.get("schema")=="vortex.design/1":
        best = report.get("best")
        if type(best)!=int or not 1<=best<=len(report["studies"]):
            raise ValueError("A selected design is required")
        report = report["studies"][best-1]
    if report.get("schema")!="vortex.schedule/1" or report.get("status")!="selected":
        raise ValueError("Use a selected steady schedule")
    if report.get("elastic"):
        raise ValueError("Time replay currently requires a rigid schedule")
    case = Case.parse(report["case"])
    plan = report["plan"]
    validate(case,plan)
    rows = report["verification"] if plan.get("verify_cells_per_radius") else report["rows"]
    path,reason = select(rows,plan)
    commands = report["selected"]
    if reason or path!=report["search_trials"] or len(commands)!=len(path) or commands!=[
            r for r in rows if r["trial"] in path]:
        raise ValueError("The saved commands differ from the selected schedule")
    for i,(c,p) in enumerate(zip(commands,plan["conditions"],strict=True),1):
        if (c["condition"]!=i or c["status"]!="eligible" or c["rpm"] not in plan["rpms"] or
                not plan["collective_deg"][0]<=c["collective_deg"]<=plan["collective_deg"][1] or
                c["required_N"]!=p["thrust_N"] or
                c["cells_per_radius"]!=plan.get("verify_cells_per_radius",case.cells_per_radius) or
                any(c[k]!=p[k] for k in ("duration_s","density_kg_m3","axial_m_s"))):
            raise ValueError("Command or flow condition differs from its plan")
    return replace(case,cells_per_radius=commands[0]["cells_per_radius"],wake_enabled=False),commands


def _change(delta,tau,limit,dt):
    return min(limit*dt,max(-limit*dt,-delta*math.expm1(-dt/tau)))


def _deficit(left,right,dt):
    """Integrate only the positive part of a linear thrust shortfall."""
    if min(left,right)>=0:
        return .5*dt*(left+right)
    if max(left,right)<=0:
        return 0.
    return .5*dt*max(left,right)**2/abs(right-left)


def simulate(case,commands,settings):
    if not isinstance(settings,dict) or set(settings)!=KEYS or any(
            number(settings[k],k)<=0 for k in KEYS):
        raise ValueError("Use positive actuator, torque, inertia and time step settings")
    p = settings
    if p["step_s"]>.02:
        raise ValueError("Choose a step up to 0.02 s and verify time resolution")
    inertia = p["inertia_kg_m2"]
    scale = math.pi/30
    rpm = commands[0]["rpm"]
    pitch = commands[0]["collective_deg"]
    energy = work = impulse = shortfall = saturated = elapsed = 0.
    trace,segments = [],[]
    v = None

    for c in commands:
        base = replace(case,axial_m_s=c["axial_m_s"],density_kg_m3=c["density_kg_m3"])
        def at(r,a):
            return Axial(replace(base,rpm=r,collective_deg=a))
        initial = at(rpm,pitch)
        if v is None:
            v = initial.equilibrium()["induced_m_s"]
        state = initial.flow(v)
        start = elapsed
        duration = c["duration_s"]
        first = len(trace)
        def record(dt,torque,clip,flow):
            trace.append(dict(time_s=elapsed,condition=c["condition"],interval_s=dt,
                              command_rpm=c["rpm"],rpm=rpm,command_deg=c["collective_deg"],
                              collective_deg=pitch,induced_m_s=v,thrust_N=flow["thrust_N"],
                              required_N=c["required_N"],drive_Nm=torque,torque_limited=clip,
                              aero_power_W=flow["power_W"],limited=flow["limited"],
                              low_confidence=flow["uncertain"],drive_Wh=work/3600))
        record(0.,None,False,state)
        while elapsed-start<duration-1e-10:
            if len(trace)>=30000:
                raise ValueError("More than 30000 dynamic steps. Shorten the command sequence")
            remaining = duration-(elapsed-start)
            if (abs(rpm-c["rpm"])<1e-6 and abs(pitch-c["collective_deg"])<1e-8
                    and abs(state["rate_m_s2"])<1e-7 and
                    -p["brake_Nm"]<=state["power_W"]/(scale*rpm)<=p["drive_Nm"]):
                # No actuator or inflow motion left. Integrate the rest of this hold directly.
                dt = remaining
                motor = state["power_W"]/(scale*rpm)
                energy += state["power_W"]*dt
                work += state["power_W"]*dt
                impulse += state["thrust_N"]*dt
                shortfall += max(0.,c["required_N"]-state["thrust_N"])*dt
                elapsed = start+duration
                record(dt,motor,False,state)
                break
            dt = min(remaining,p["step_s"],.24*base.radius_m/max(1.,2*base.axial_m_s+4*v))
            target = _change(c["rpm"]-rpm,p["rpm_tau_s"],p["rpm_rate_s"],dt)
            dp = _change(c["collective_deg"]-pitch,p["pitch_tau_s"],p["pitch_rate_deg_s"],dt)
            dr = target
            for _ in range(10):
                mid = rpm+.5*dr
                result = at(mid,pitch+.5*dp).advance(v,dt)
                drag = result["energy_J"]/(scale*mid*dt)
                demand = drag+inertia*scale*target/dt
                motor = max(-p["brake_Nm"],min(p["drive_Nm"],demand))
                correction = (motor-drag)*dt/(inertia*scale)
                if abs(dr-correction)<1e-8:
                    break
                dr = correction
            else:
                raise ValueError("Torque balance did not converge. Reduce the time step")
            if rpm+dr<1:
                raise ValueError("Rotor stalled under the specified drive torque")
            clip = motor!=demand
            work += motor*scale*mid*dt
            energy += result["energy_J"]
            impulse += result["impulse_Ns"]
            before = state["thrust_N"]
            saturated += dt if clip else 0.
            rpm += dr
            pitch += dp
            elapsed += dt
            v = result["induced_m_s"]
            state = at(rpm,pitch).flow(v)
            shortfall += _deficit(c["required_N"]-before,c["required_N"]-state["thrust_N"],dt)
            for flag in ("limited","uncertain"):
                state[flag] |= result[flag]
            record(dt,motor,clip,state)
        part = trace[first:]
        segments.append(dict(condition=c["condition"],rpm=rpm,collective_deg=pitch,
                             end_thrust_N=state["thrust_N"],min_thrust_N=min(x["thrust_N"] for x in part),
                             max_thrust_N=max(x["thrust_N"] for x in part),
                             achieved=abs(rpm-c["rpm"])<.1 and abs(pitch-c["collective_deg"])<.001))
    kinetic = .5*inertia*scale**2*(rpm**2-commands[0]["rpm"]**2)
    residual = work-energy-kinetic
    if abs(residual)>1e-6*max(1.,abs(work),abs(energy)):
        raise ValueError("Mechanical work balance failed. Reduce the time step")
    warnings = []
    if saturated:
        warnings.append("Drive or brake torque saturated.")
    if any(not s["achieved"] for s in segments):
        warnings.append("One or more segments ended before the controls settled.")
    if any(x["limited"] or x["low_confidence"] for x in trace):
        warnings.append("Check polar bounds and confidence during transitions.")
    if shortfall>1e-6:
        warnings.append("Predicted thrust falls below demand during replay.")
    if any(x["thrust_N"]<=0 or x["aero_power_W"]<=0 for x in trace):
        warnings.append("Outside positive powered flight.")
    return dict(schema="vortex.transient/1",settings=p,commands=commands,case=case.data(),
                trace=trace,segments=segments,duration_s=elapsed,drive_Wh=work/3600,
                aero_Wh=energy/3600,kinetic_change_J=kinetic,balance_error_J=residual,
                impulse_Ns=impulse,deficit_Ns=shortfall,saturated_s=saturated,warnings=warnings,
                scope="Uniform dynamic inflow from first equilibrium. Signed shaft work. No electrical model.")


def replay(report,settings):
    return simulate(*inputs(report),settings)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("schedule",type=Path)
    p.add_argument("drive",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        result = replay(*(json.loads(path.read_text(encoding="utf-8-sig"))
                          for path in (args.schedule,args.drive)))
        args.out.mkdir(parents=True)
        for name in ("segments","trace"):
            (args.out/(name+".csv")).write_text(csv_text(result[name]),encoding="utf-8",newline="")
        (args.out/"transient.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(len(result["trace"]),"samples",result["drive_Wh"],"Wh",result["warnings"])
    except (ValueError,TypeError,IndexError,KeyError,AttributeError,ArithmeticError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
