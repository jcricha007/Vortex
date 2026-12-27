"""One-way, prescribed-convection tip filaments and phase-resolved blade loads."""
import argparse
import json
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

from .case import Case
from .disk import Disk
from .output import csv_text, records
from .solver import Run
from .surface import rotate

TAU = 2*np.pi


def induced(points, start, end, gamma, core):
    """Finite segment, exact line integral of the smoothed Biot-Savart kernel."""
    ds = end - start
    length = np.linalg.norm(ds)
    if length < 1e-14:
        return np.zeros_like(points)
    unit = ds/length
    rel = points - start
    along = rel @ unit
    normal = np.cross(unit, rel)
    rho2 = np.einsum("...i,...i->...", normal, normal) + core**2
    tail = length - along
    weight = along/np.sqrt(rho2 + along**2) + tail/np.sqrt(rho2 + tail**2)
    return (gamma/(4*np.pi) * weight/rho2)[..., None]*normal


def path(field, rotor, offset, dt, samples):
    """Integrate one tip in a frame rotating with the blade, newest point first."""
    coords = np.array([field["r_m"][0], field["z_m"][0]])
    h = field["r_m"][1]-coords[0]
    grid = np.stack([field[k] for k in ("radial_m_s", "axial_m_s", "swirl_m_s")], axis=2)

    def rhs(x):
        a, b = (x[:2]-coords)/h
        if not (0 <= a < grid.shape[0]-1 and 0 <= b < grid.shape[1]-1):
            return None
        i, j = int(a), int(b)
        a, b = a-i, b-j
        v, u, w = ((1-a)*((1-b)*grid[i,j] + b*grid[i,j+1])
                   + a*((1-b)*grid[i+1,j] + b*grid[i+1,j+1]))
        return np.array([v, u, w/x[0] - rotor.rotation*rotor.omega])

    x = np.array([rotor.radius_m, offset*rotor.radius_m, 0.])
    trail = [x]
    for _ in range(samples):
        k = rhs(x)
        if k is None:
            break
        mid = rhs(x + .5*dt*k)
        if mid is None:
            break
        x = x + dt*mid
        if rhs(x) is None:
            break
        trail.append(x)
    r, z, angle = np.array(trail).T
    return np.column_stack((r*np.cos(angle), r*np.sin(angle), z))


class Filament:
    def __init__(self, rotor, offset, rings, field, dt, steps, core):
        self.rotor = rotor
        self.xyz = path(field, rotor, offset, dt, steps)
        self.core = rotor.radius_m*core
        self.speed = rotor.rotation*rotor.omega
        self.phase = np.deg2rad(rotor.phase_deg)
        w = np.hypot(rings["axial_m_s"], self.speed*rotor.radius_m*np.array(rings["r_over_R"])
                     - rings["swirl_m_s"])
        strength = .5*w*rings["chord_m"]*rings["Cl"]*rings["tip_factor"]
        outboard = strength[np.array(rings["r_over_R"]) >= .7]
        self.gamma = float(-rotor.rotation*outboard[np.argmax(abs(outboard))])

    def angle(self, t):
        return self.phase + self.speed*t


class Receiver:
    """Accumulate one new segment per source age step on a periodic polar grid."""
    def __init__(self, rotor, offset, rings, sources):
        self.rotor, self.disk = rotor, Disk(rotor)
        self.u = np.array(rings["axial_m_s"])
        self.w = np.array(rings["swirl_m_s"])
        self.azimuths = TAU*np.arange(rotor.blade_count)/rotor.blade_count
        self.tables = []
        for source in sources:
            blades = source.rotor.blade_count
            count = (192//blades)*blades
            theta = TAU*np.arange(count)/count
            er = np.c_[np.cos(theta), np.sin(theta), np.zeros(count)]
            et = np.c_[-np.sin(theta), np.cos(theta), np.zeros(count)]
            points = self.disk.r[:, None, None]*er
            points[:, :, 2] = offset*rotor.radius_m
            tab = np.zeros((len(self.u), count//blades, 2))
            self.tables.append((source, points, et, tab))

    def sample(self, step, t):
        c = self.rotor
        theta = self.azimuths + np.deg2rad(c.phase_deg) + c.rotation*c.omega*t
        delta = np.zeros((len(self.u), c.blade_count, 2))
        for source, points, tangent, tab in self.tables:
            blades = source.rotor.blade_count
            period = tab.shape[1]
            if 0 < step < len(source.xyz):
                v = induced(points, source.xyz[step-1], source.xyz[step], source.gamma, source.core)
                uv = np.stack((v[..., 2], np.einsum("ijk,jk->ij", v, tangent)), axis=2)
                # Replicate equally spaced blades. Remove the axisymmetric component
                # already represented by the converged disk field.
                sector = uv.reshape(len(self.u), blades, period, 2).sum(axis=1)
                tab += sector - sector.mean(axis=1, keepdims=True)
            index = ((theta-source.angle(t))*blades/TAU % 1)*period
            left = np.floor(index).astype(int)
            frac = (index-left)[:, None]
            delta += tab[:, left % period]*(1-frac) + tab[:, (left+1) % period]*frac
        loads = self.disk.loads(self.u + delta[:, :, 0].T, c.rotation*(self.w + delta[:, :, 1].T))
        thrust = loads["dT_N"].sum(axis=1)/c.blade_count
        torque = c.rotation*loads["dQ_Nm"].sum(axis=1)/c.blade_count
        # Root reactions use the same straight reference line and signs as blade_loads.
        arm = self.disk.r - c.root*c.radius_m
        ft = -c.rotation*loads["dQ_Nm"]/(self.disk.r*c.blade_count)
        flap = loads["dT_N"] @ arm / c.blade_count
        edge = ft @ arm
        roots = {}
        for i, (lift, tangent, m, e) in enumerate(zip(thrust, ft.sum(axis=1), flap, edge), 1):
            prefix = f"blade_{i}_root_"
            roots.update({prefix+"axial_N": float(-lift), prefix+"tangent_N": float(tangent),
                          prefix+"flap_Nm": float(m), prefix+"edge_Nm": float(e)})
        return dict(time_s=t, phase_deg=float(np.rad2deg(theta[0]) % 360),
                    thrust_N=float(thrust.sum()), torque_Nm=float(torque.sum()),
                    power_W=float(c.rotation*c.omega*torque.sum()),
                    limited=bool(loads["polar_limited"].any()), **roots,
                    **{f"blade_{i+1}_N":float(x) for i,x in enumerate(thrust)})


def simulate(result, steps_per_rev=None, revs=None, core=None, progress=None):
    if not result["summary"]["converged"]:
        raise ValueError("Wake analysis requires a converged mean field")
    case = Case.parse(result["case"])
    steps_per_rev = case.wake_steps_per_rev if steps_per_rev is None else steps_per_rev
    revs = case.wake_revolutions if revs is None else revs
    core = case.wake_core_R if core is None else core
    rotors = case.stages()
    if (type(steps_per_rev) is not int or not 24 <= steps_per_rev <= 720
            or type(revs) is not int or not 2 <= revs <= 30 or not .005 <= core <= .2):
        raise ValueError("Use 24-720 steps per revolution, 2-30 revolutions, 0.005-0.2 R core")
    dt = TAU/(case.omega*steps_per_rev)
    steps = revs*steps_per_rev
    if any(r.omega*dt > TAU/24 + 1e-9 or
           r.blade_count*abs(r.rotation*r.omega-s.rotation*s.omega)*dt > TAU/4 + 1e-9
           for r,_ in rotors for s,_ in rotors):
        raise ValueError("Increase steps per revolution to resolve the fastest blade passage")
    setup = [(r, z, stage["rings"]) for (r,z),stage in zip(rotors, result["stages"], strict=True)]
    sources = [Filament(*args, result["field"], dt, steps, core) for args in setup]
    stages = []
    for i, args in enumerate(setup):
        rotor, offset, _ = args
        src = sources[i]
        receiver = Receiver(*args, sources)
        history = []
        for k in range(steps+1):
            history.append(receiver.sample(k, k*dt))
            if progress and k % 12 == 0:
                progress(i+1, k, steps)
        loads = np.array([[h["thrust_N"], h["torque_Nm"]] for h in history[1:]])
        turns = loads.reshape(revs, steps_per_rev, 2).mean(axis=1)
        drift = abs(turns[-1]-turns[-2])/np.maximum(abs(turns[-1]), 1e-9)
        stages.append(dict(
            stage=i+1, origin_z_m=offset*rotor.radius_m, gamma_m2_s=src.gamma,
            tip_path_m=src.xyz.tolist(), truncated=len(src.xyz) < steps+1,
            blade_passage_Hz=rotor.blade_count*rotor.rpm/60,
            encounter_Hz=[s.rotor.blade_count*abs(s.speed-src.speed)/TAU for s in sources if s != src],
            mean_thrust_N=float(turns[-1, 0]), mean_torque_Nm=float(turns[-1, 1]),
            thrust_range_N=float(np.ptp(loads[-steps_per_rev:, 0])),
            thrust_drift=float(drift[0]), torque_drift=float(drift[1]), history=history,
            polar_limited=any(h["limited"] for h in history)))
    return dict(model="Mean-flow-convected tip filaments", dt_s=dt, core_R=core,
                steps_per_rev=steps_per_rev, revolutions=revs, stages=stages)


def trajectories(case, wake):
    steps = wake["revolutions"]*wake["steps_per_rev"]
    t = steps*wake["dt_s"]
    for (c,_), stage in zip(case.stages(), wake["stages"], strict=True):
        phase = np.deg2rad(c.phase_deg) + c.rotation*c.omega*t
        for blade in range(c.blade_count):
            yield stage["stage"], blade+1, rotate(stage["tip_path_m"], phase + TAU*blade/c.blade_count)


def wake_files(result):
    from .spectrum import files as spectrum_files
    wake = result["wake"]
    case = Case.parse(result["case"])
    files = {"wake.json": json.dumps(wake, allow_nan=False)+"\n"}
    files.update(spectrum_files(wake))
    for s in wake["stages"]:
        files[f"loads-{s['stage']}.csv"] = csv_text(s["history"])
    points, lines = [], []
    for stage, blade, path_xyz in trajectories(case, wake):
        first = len(points)
        for index, (x,y,z) in enumerate(path_xyz):
            points.append(dict(stage=stage, blade=blade, age_s=index*wake["dt_s"], x_m=x, y_m=y, z_m=z,
                               r_R=np.hypot(x,y)/case.radius_m, z_R=z/case.radius_m))
        lines.append(str(len(path_xyz))+" "+" ".join(map(str, range(first, len(points)))))
    files["trajectories.csv"] = csv_text(points)
    files["wake.vtk"] = (
        "# vtk DataFile Version 3.0\nVortex tip filaments (m)\nASCII\nDATASET POLYDATA\n"
        f"POINTS {len(points)} double\n" +
        "".join(f"{p['x_m']} {p['y_m']} {p['z_m']}\n" for p in points)
        + f"LINES {len(lines)} {len(lines)+len(points)}\n" + "\n".join(lines)
        + f"\nPOINT_DATA {len(points)}\nSCALARS age_s double 1\nLOOKUP_TABLE default\n"
        + "".join(f"{p['age_s']}\n" for p in points))
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--steps-per-rev", type=int)
    parser.add_argument("--revs", type=int)
    parser.add_argument("--core", type=float, help="smoothing radius / R")
    parser.add_argument("--phase", type=float, help="secondary phase, degrees")
    args = parser.parse_args()
    try:
        case = Case.read(args.case)
        case = replace(case, wake_enabled=True, **{key:value for key,value in (
            ("wake_steps_per_rev",args.steps_per_rev), ("wake_revolutions",args.revs),
            ("wake_core_R",args.core)) if value is not None})
        if args.phase is not None:
            if len(case.stages()) < 2:
                raise ValueError("Phase offset requires an enabled secondary rotor")
            case = replace(case, secondary=dict(case.secondary, phase_deg=args.phase))
        if args.out.exists():
            raise ValueError("Choose an unused output directory")
        result = Run(case).solve()
        wake = result["wake"] = simulate(result)
        files = records(result)
        args.out.mkdir(parents=True)
        for name, body in files.items():
            (args.out / name).write_text(body, encoding="utf-8", newline="\n")
        print("Exploratory tip filaments. See summary.json for mean-flow warnings.")
        for stage in wake["stages"]:
            print(json.dumps({k:v for k,v in stage.items() if k not in ("history", "tip_path_m")}))
    except (ValueError, ArithmeticError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
