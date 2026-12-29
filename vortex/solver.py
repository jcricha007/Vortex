"""March one or two loaded rotors toward a steady axisymmetric wake."""
from collections import deque
from dataclasses import replace

import numpy as np

from .disk import Disk
from .coverage import assess
from .grid import Grid
from .reference import bemt


def totals(case, loads, power=None):
    t = float(loads["dT_N"].sum())
    q = float(loads["dQ_Nm"].sum())
    area = np.pi * case.radius_m**2
    ref = case.density_kg_m3 * area * case.tip_speed**2
    if power is None:
        power = q * case.omega
    ideal = (np.sqrt(0.25 * case.axial_m_s**2 + t / (2 * case.density_kg_m3 * area))
             - 0.5 * case.axial_m_s) if t > 0 else None
    return {
        "thrust_N": t, "torque_Nm": q, "shaft_power_W": power,
        "CT": t / ref, "CQ": q / (ref * case.radius_m), "CP": power / (ref * case.tip_speed),
        "tip_mach": case.tip_mach, "disk_loading_Pa": t / area,
        "ideal_induced_m_s": ideal,
        "figure_of_merit": t * ideal / power if t > 0 and power > 0 and not case.axial_m_s else None,
        "propulsive_efficiency": t * case.axial_m_s / power
        if t > 0 and power > 0 and case.axial_m_s else None,
    }


def diagnostics(case, loads, summary):
    notes = list(case.source_notes)
    if case.root_cutout > case.sections[0][0]:
        notes.append(f"Stations retained. Aerodynamic loading starts at r/R = {case.root:.4g}.")
    if case.polar is None and case.polar_grid is None:
        notes.append("Generic section model. No measured airfoil polar or Reynolds correction.")
        if case.zero_lift_deg:
            notes.append("Spanwise zero-lift correction. The lift cap and drag law are still generic.")
    if case.polar_grid and case.polar_grid["source"].startswith("Thin airfoil |"):
        if "smooth plate Re drag" in case.polar_grid["source"]:
            notes.append("Screening estimate. Only drag varies with Reynolds number. No stall or Mach correction.")
        else:
            notes.append("Thin-airfoil estimate with assumed drag. No stall, thickness, Reynolds or Mach correction.")
    if loads["polar_limited"].any():
        notes.append("Lift capped or tabulated polar bounds reached. Loads are unreliable.")
    confidence = loads["polar_confidence"]
    if ((confidence >= 0) & (confidence < 0.8)).any():
        notes.append("Section polar confidence below 0.8. Check the source data.")
    if max(case.tip_mach, loads["mach"].max()) > 0.3:
        notes.append("Mach exceeds 0.3. Compressibility is omitted.")
    if loads["Re"].min() < 100000:
        notes.append("Section Reynolds number below 100,000. Check low-Re polar data.")
    if summary["thrust_N"] <= 0 or summary["shaft_power_W"] <= 0 or (loads["axial_m_s"] < 0).any():
        notes.append("Nonpropulsive loading or reversed disk flow outside the intended regime.")
    if max(summary["figure_of_merit"] or 0, summary["propulsive_efficiency"] or 0) > 1:
        notes.append("Efficiency exceeds the ideal bound. Reject this operating point.")
    if not summary["converged"]:
        notes.append("Step limit reached. Inspect convergence before using this result.")
    return notes


class Run:
    def __init__(self, case, *, shift_cells=0.):
        self.case = case
        self.grid = g = Grid(case)
        if type(shift_cells) not in (int,float) or not -.5 <= shift_cells <= .5:
            raise ValueError("Mesh offset must be within half an axial cell")
        # Move the coordinate origin relative to the mesh. Disk coordinates,
        # separation and mesh pitch remain fixed in physical units.
        self.shift_cells = shift_cells
        if shift_cells:
            g.plane += shift_cells
            g.z -= shift_cells*g.h
        self.stages = []
        for rotor, offset in case.stages():
            disk = Disk(rotor)
            pos = offset * case.cells_per_radius + shift_cells
            face = int(np.floor(pos))
            j = g.shape[0] + face
            weight = pos - face
            faces = [(j, 1 - weight)]
            if weight:
                faces.append((j+1, weight))
            self.stages.append((disk, faces, offset))
        self.disk = self.stages[0][0]
        nr, nz = g.shape
        self.u = np.full((nr, nz + 1), float(case.axial_m_s))
        self.v = np.zeros((nr + 1, nz))
        self.angular = np.zeros(g.shape)
        self.mass = g.volume * case.density_kg_m3
        self.p = np.zeros(g.shape)
        self.time = self.travel = 0.0
        self.steps = 0
        self.history = []
        self.window = deque(maxlen=3)
        self.converged = False
        self.initialization = None

    def initialize_from(self, coarse):
        """Start a fresh solve from a settled coarser solution of the same case."""
        n = coarse.case.cells_per_radius
        if (self.steps or self.history or self.initialization or not coarse.converged or
                n >= self.case.cells_per_radius or replace(self.case,cells_per_radius=n)!=coarse.case):
            raise ValueError("Require a fresh run and a settled coarser grid with matching inputs")

        def axes(g):
            faces = (np.arange(g.shape[1]+1)-g.plane)*g.h
            return ((g.r[:,0],faces),(g.rf[:,0],g.z),(g.r[:,0],g.z))

        # u and v live on different faces. Interpolate r*w at cell centres,
        # then project once so the new grid starts with balanced mass flux.
        g = self.grid
        for src,dest,(r,z),(rr,zz) in zip((coarse.u,coarse.v,coarse.angular),
                (self.u,self.v,self.angular),axes(coarse.grid),axes(g),strict=True):
            along = np.array([np.interp(zz,z,row) for row in src])
            dest[:] = np.array([np.interp(rr,r,col) for col in along.T]).T
        # Rounded domain extents may put the new inlet just inside the old one.
        self.u[:,0] = self.case.axial_m_s
        self.v[0] = 0.
        g.project(self.u,self.v,1.)
        self.initialization = dict(cells_per_radius=n,steps=coarse.steps,
                                   max_divergence_s_inv=float(np.abs(g.divergence(self.u,self.v)).max()))

    def sample(self, index=0):
        disk, faces, _ = self.stages[index]
        i = disk.active
        axial = sum(weight*self.u[i, j] for j, weight in faces)
        angular = sum(weight*self.angular[i,j-1:j+1].mean(axis=1) for j, weight in faces)
        swirl = angular / self.grid.r[i, 0]
        loads = disk.loads(axial, disk.case.rotation*swirl)
        loads["swirl_m_s"] = swirl
        loads["dQ_Nm"] *= disk.case.rotation
        return loads

    def sample_all(self):
        return [self.sample(i) for i in range(len(self.stages))]

    def advance(self, loads):
        g, u, v, angular = self.grid, self.u, self.v, self.angular
        du, dv, dl = g.transport(u, v, angular)
        force_scale = 0.
        if isinstance(loads, dict):
            loads = [loads]
        for (disk, faces, _), stage in zip(self.stages, loads, strict=True):
            i = disk.parents
            thrust,torque = disk.integrate(stage)
            forcing = thrust / self.mass[i]
            moment = torque / self.mass[i]
            for j, weight in faces:
                du[i, j - 1] += weight * forcing
                dl[i, j - 1:j + 1] += (0.5 * weight * moment)[:, None]
            force_scale = max(force_scale, np.max(np.abs(forcing)),
                              np.max(np.abs(moment) / g.r[i, 0]))
        scale = (np.max(np.abs(u)) + np.max(np.abs(v)) + np.max(np.abs(angular / g.r))
                 + np.sqrt(force_scale * g.h) + 6 * g.nu / g.h)
        dt = 0.55 * g.h / max(scale, 0.01 * self.case.tip_speed)
        u[:, 1:-1] += dt * du
        v[1:-1] += dt * dv
        angular += dt * dl
        # A zero-gradient predictor on incoming characteristics can pump energy
        # into the domain. Limit reverse outlet flux and apply a kinetic head
        # correction to entrainment through the cylindrical pressure boundary.
        u[:, -1] = np.maximum(u[:, -2], 0)
        v[-1] = v[-2] + (dt / g.h) * np.minimum(v[-2], 0)**2
        self.p = g.project(u, v, dt) * self.case.density_kg_m3
        peak = np.max(np.abs(u))
        if not np.isfinite(peak) or peak > 3 * max(self.case.tip_speed, self.case.axial_m_s):
            raise ValueError("Unstable velocity field. Check geometry, polar and operating point")
        self.steps += 1
        self.time += dt
        self.travel += max(peak, 0.01 * self.case.tip_speed) * dt / self.case.radius_m

    def checkpoint(self, loads):
        values = np.array([[s["dT_N"].sum(), s["dQ_Nm"].sum()] for s in loads])
        t, q = values.sum(axis=0)
        state = (self.u.copy(), self.v.copy(), self.angular / self.grid.r)
        error, drift, component, worst_r, worst_z = None, None, None, None, None
        if self.window:
            last = self.window[-1][1]
            for key,a,b in zip(("axial","radial","swirl"),state,last):
                delta = np.abs(a-b)
                maximum = float(delta.max())
                if error is None or maximum>error:
                    error,component = maximum,key
                    i,j = np.unravel_index(delta.argmax(),delta.shape)
                    worst_r = float(i+(0 if key=="radial" else .5))/self.case.cells_per_radius
                    worst_z = float(j-self.grid.plane+(0 if key=="axial" else .5))/self.case.cells_per_radius
            error = float(error / max(np.max(np.abs(self.u)), 1e-8))
            drift = float(max(np.max(abs(values-a)/np.maximum(abs(values),1e-12)) for a,_ in self.window))
        row = {"step": self.steps, "time_s": self.time, "travel_R": self.travel,
               "thrust_N": t, "torque_Nm": q, "load_change": drift, "field_change": error,
               "field_component":component,"field_r_R":worst_r,"field_z_R":worst_z}
        for i, (thrust, torque) in enumerate(values, 1):
            row[f"T{i}_N"], row[f"Q{i}_Nm"] = thrust, torque
        self.history.append(row)
        self.window.append((values, state))
        return row

    def solve(self, progress=None, *, min_travel_R=10.):
        if type(min_travel_R) not in (int,float) or not 10<=min_travel_R<=1000:
            raise ValueError("Minimum flow travel must be between 10 and 1000 radii")
        loads = self.sample_all()
        last = self.checkpoint(loads)
        stable = 0
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            while self.steps < self.case.max_steps:
                self.advance(loads)
                loads = self.sample_all()
                if self.travel - last["travel_R"] >= 0.5:
                    last = self.checkpoint(loads)
                    good = (self.travel >= min_travel_R and last["load_change"] < 0.001
                            and last["field_change"] < 0.003
                            and last.get("twist_residual_deg",0.)<=1.e-4)
                    stable = stable + 1 if good else 0
                    if stable >= 3:
                        self.converged = True
                        break
                if progress and self.steps % 25 == 0:
                    progress(self.steps, last)
        if self.steps != last["step"]:
            self.checkpoint(loads)
        return self.result(loads)

    def result(self, loads):
        c, g = self.case, self.grid
        stages, notes = [], []
        for (disk, _, offset), rings in zip(self.stages, loads, strict=True):
            rotor = disk.case
            power = float(rings["dQ_Nm"].sum()*rotor.rotation*rotor.omega)
            s = totals(rotor, rings, power)
            s["converged"] = self.converged
            notes.extend(diagnostics(rotor, rings, s))
            stages.append({"origin_m": [0, 0, offset*c.radius_m], "axis": [0, 0, rotor.rotation],
                           "rpm": rotor.rpm, "blade_count": rotor.blade_count, "root": rotor.root,
                           "phase_deg": rotor.phase_deg, "summary": s,
                           "rings": {k: v.tolist() for k, v in rings.items()}})
        combined = {k: np.concatenate([s[k] for s in loads]) for k in ("dT_N", "dQ_Nm")}
        summary = totals(c, combined, sum(s["summary"]["shaft_power_W"] for s in stages))
        summary["tip_mach"] = max(s["summary"]["tip_mach"] for s in stages)
        if len(stages)>1:
            notes.append("Coaxial disk average. Phase is only used by the unsteady wake model.")
        div = float(np.max(np.abs(g.divergence(self.u, self.v))))
        summary.update({
            "converged": self.converged, "steps": self.steps, "time_s": self.time,
            "max_divergence_s_inv": div, "grid_cells": int(np.prod(g.shape)),
            "effective_viscosity_m2_s": g.nu,
            "active_root_fraction": c.root,
            "load_change": self.history[-1]["load_change"],
            "field_change": self.history[-1]["field_change"],
        })
        if self.initialization:
            summary["initialization"] = self.initialization
        if self.shift_cells:
            summary["axial_grid_shift_cells"] = self.shift_cells
        return {
            "case": c.data(), "summary": summary, "warnings": list(dict.fromkeys(notes)),
            "coverage": assess(c, stages, self.converged),
            "stages": stages,
            "reference": bemt(c),
            "history": self.history, "rings": stages[0]["rings"],
            "field": {
                "r_m": g.r[:, 0].tolist(), "z_m": g.z.tolist(),
                "axial_m_s": (0.5 * (self.u[:, :-1] + self.u[:, 1:])).tolist(),
                "radial_m_s": (0.5 * (self.v[:-1] + self.v[1:])).tolist(),
                "swirl_m_s": (self.angular / g.r).tolist(), "pressure_Pa": self.p.tolist(),
            },
        }
