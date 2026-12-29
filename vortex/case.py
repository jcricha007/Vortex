"""SI case boundary. A section is (r/R, chord in m, twist in degrees)."""
import csv
import io
import json
import math
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path


MAX_CELLS = 60
MAX_DOMAIN_SCALE = 2


def number(x, label):
    if type(x) not in (int, float) or not -1e100 < x < 1e100:
        raise ValueError(f"{label} must be a finite number")
    return float(x)


def table(rows, label, limits):
    if not isinstance(rows, (list, tuple)) or not 2 <= len(rows) <= 2048:
        raise ValueError(f"{label} needs 2 to 2048 rows")
    parsed = []
    for i, row in enumerate(rows, 1):
        if not isinstance(row, (list, tuple)) or len(row) != 3:
            raise ValueError(f"{label} row {i} needs three numbers")
        values = tuple(number(x, label) for x in row)
        for x, (lo, hi, unit) in zip(values, limits):
            if not lo <= x <= hi:
                raise ValueError(f"{label} row {i} requires {unit} in [{lo}, {hi}]")
        if parsed and values[0] <= parsed[-1][0]:
            raise ValueError(f"{label} first column must be strictly increasing")
        parsed.append(values)
    return tuple(parsed)


def sections_table(rows, max_chord):
    rows = table(rows, "Sections", (
        (0, 1, "r/R"), (1e-6, max_chord, "chord (m)"), (-90, 90, "twist (°)")))
    if rows[-1][0] != 1 or rows[0][0] > 0.7:
        raise ValueError("Start at 0–0.70 R and end at exactly 1 R")
    return rows


@dataclass(frozen=True)
class Case:
    schema: str
    name: str
    radius_m: float
    blade_count: int
    rpm: float
    collective_deg: float
    axial_m_s: float
    density_kg_m3: float
    viscosity_m2_s: float
    speed_of_sound_m_s: float
    sections: tuple
    cells_per_radius: int
    max_steps: int
    root_cutout: float = 0.05
    eddy_viscosity_ratio: float = 0.0005
    polar: tuple | None = None
    source_notes: tuple = ()
    polar_grid: dict | None = None
    domain_scale: float = 1.0
    rotation: int = 1
    phase_deg: float = 0.0
    secondary: dict | None = None
    wake_enabled: bool = True
    wake_steps_per_rev: int = 72
    wake_revolutions: int = 4
    wake_core_R: float = .04
    zero_lift_deg: tuple | None = None
    tip_subdivisions: int = 1

    def __post_init__(self):
        if self.schema != "vortex.case/1":
            raise ValueError("Expected vortex.case/1")
        if not isinstance(self.name, str) or not self.name.strip() or len(self.name) > 100:
            raise ValueError("Enter a case name up to 100 characters")
        for key, low, high in [
            ("blade_count", 1, 12), ("cells_per_radius", 8, MAX_CELLS), ("max_steps", 1, 20000),
            ("radius_m", 0.005, 30), ("rpm", 1, 100000), ("collective_deg", -60, 60),
            ("axial_m_s", 0, 150), ("density_kg_m3", 0.01, 5),
            ("viscosity_m2_s", 1e-7, 0.01), ("speed_of_sound_m_s", 180, 500),
            ("eddy_viscosity_ratio", 0, 0.01),
            ("root_cutout", 0.05, 0.70),
            ("domain_scale", 1, MAX_DOMAIN_SCALE),
            ("phase_deg", -360, 360),
            ("wake_steps_per_rev", 24, 720), ("wake_revolutions", 2, 30),
            ("wake_core_R", .005, .2),
        ]:
            raw = getattr(self, key)
            if key in ("blade_count", "cells_per_radius", "max_steps", "wake_steps_per_rev",
                       "wake_revolutions") and type(raw) is not int:
                raise ValueError(f"{key} must be an integer")
            if not low <= number(raw, key) <= high:
                raise ValueError(f"{key} must be between {low} and {high}")
        if not 1 <= self.tip_speed or self.tip_mach > 0.65:
            raise ValueError("Require tip speed ≥ 1 m/s and helical tip Mach ≤ 0.65")
        rows = sections_table(self.sections, self.radius_m)
        object.__setattr__(self, "sections", rows)
        active = [row for row in rows if row[0] >= self.root_cutout]
        if active[0][0] > self.root_cutout and rows[0][0] < self.root_cutout:
            a, b = rows[len(rows) - len(active) - 1], active[0]
            t = (self.root_cutout - a[0]) / (b[0] - a[0])
            active.insert(0, tuple(x + (y - x) * t for x, y in zip(a, b)))
        for r, chord, twist in active:
            if not 0 <= twist + self.collective_deg <= 60:
                raise ValueError("Each section needs 0–60° total pitch (twist + collective)")
            if chord * self.blade_count > 2 * math.pi * r * self.radius_m:
                raise ValueError("Section solidity exceeds 1. Check cutout, radius, chord and blade count")
        if self.zero_lift_deg is not None:
            if self.polar_grid is not None or self.polar is not None:
                raise ValueError("Zero-lift offsets apply only to generic sections")
            offsets = self.zero_lift_deg
            if (not isinstance(offsets, (list,tuple)) or not 1 <= len(offsets) <= 256
                    or any(not isinstance(p,(list,tuple)) or len(p)!=2 for p in offsets)):
                raise ValueError("Expected zero-lift rows of radius fraction and angle in degrees")
            curve = tuple((number(x,"r/R"), number(y,"zero lift")) for x,y in offsets)
            if (any(not 0 <= x <= 1 or abs(y)>30 for x,y in curve)
                    or any(a[0]>=b[0] for a,b in zip(curve,curve[1:]))):
                raise ValueError("Use increasing radii in 0-1 and zero-lift angles within 30 degrees")
            object.__setattr__(self, "zero_lift_deg", curve)
        if self.polar_grid is not None:
            from .polars import PolarGrid
            if self.polar is not None:
                raise ValueError("Choose a polar grid or a single polar, not both")
            object.__setattr__(self, "polar_grid", PolarGrid(self.polar_grid).data)
        if self.polar is not None:
            polars = table(self.polar, "Polar", (
                (-180, 180, "alpha (°)"), (-5, 5, "Cl"), (0, 5, "Cd")))
            object.__setattr__(self, "polar", polars)
        if (not isinstance(self.source_notes, (list, tuple)) or len(self.source_notes) > 8
                or any(not isinstance(s, str) or len(s) > 250 for s in self.source_notes)):
            raise ValueError("Invalid source notes")
        object.__setattr__(self, "source_notes", tuple(self.source_notes))
        if type(self.rotation) is not int or self.rotation not in (-1, 1):
            raise ValueError("Rotation must be +1 or -1 about +Z")
        if type(self.wake_enabled) is not bool:
            raise ValueError("Wake enabled must be boolean")
        if type(self.tip_subdivisions) is not int or self.tip_subdivisions not in (1,2,4,8):
            raise ValueError("Use 1, 2, 4 or 8 tip subdivisions")
        if self.secondary is not None:
            allowed = {"enabled", "spacing_R", "rpm", "rpm_ratio", "rotation", "collective_deg", "phase_deg",
                       "blade_count", "sections", "root_cutout", "polar", "polar_grid", "zero_lift_deg"}
            s = self.secondary
            if not isinstance(s, dict) or s.keys() - allowed:
                raise ValueError("Invalid secondary rotor fields")
            if type(s.get("enabled", True)) is not bool:
                raise ValueError("Secondary enabled must be boolean")
            if "rpm_ratio" in s:
                if "rpm" in s or number(s["rpm_ratio"], "Speed ratio") <= 0:
                    raise ValueError("Use a positive secondary rpm_ratio or fixed rpm, never both")
            gap = number(s.get("spacing_R"), "Secondary spacing in R")
            if not 0.15 <= gap <= 3:
                raise ValueError("Set secondary spacing to 0.15–3 R")
            self.secondary_case()

    def secondary_case(self):
        if self.secondary is None:
            return None
        opts = {k: v for k, v in self.secondary.items() if k not in ("enabled", "spacing_R")}
        opts.setdefault("rotation", -self.rotation)
        if "rpm_ratio" in opts:
            opts["rpm"] = self.rpm * opts.pop("rpm_ratio")
        opts.setdefault("phase_deg", 0)
        if "polar_grid" in opts:
            opts.setdefault("polar", None)
        if "polar" in opts:
            opts.setdefault("polar_grid", None)
        if opts.get("polar_grid") is not None or opts.get("polar") is not None:
            opts.setdefault("zero_lift_deg", None)
        elif opts.get("zero_lift_deg") is not None:
            opts.setdefault("polar_grid", None)
            opts.setdefault("polar", None)
        return replace(self, secondary=None, **opts)

    def stages(self):
        stages = [(self, 0.0)]
        if self.secondary and self.secondary.get("enabled", True):
            stages.append((self.secondary_case(), self.secondary["spacing_R"]))
        return stages

    @property
    def root(self):
        return max(self.root_cutout, self.sections[0][0])

    @property
    def omega(self):
        return self.rpm * math.pi / 30

    @property
    def tip_speed(self):
        return self.omega * self.radius_m

    @property
    def tip_mach(self):
        return math.hypot(self.tip_speed, self.axial_m_s) / self.speed_of_sound_m_s

    def data(self):
        data = asdict(self)
        if self.tip_subdivisions==1:
            data.pop("tip_subdivisions")
        return data

    @classmethod
    def parse(cls, obj):
        if not isinstance(obj, dict):
            raise ValueError("Expected a JSON object")
        keys = {f.name for f in fields(cls)}
        if obj.keys() - keys:
            raise ValueError(f"Unknown case fields: {sorted(obj.keys() - keys)}")
        try:
            return cls(**obj)
        except TypeError as exc:
            raise ValueError(f"Invalid case: {exc}") from exc

    @classmethod
    def read(cls, path):
        return cls.parse(json.loads(Path(path).read_text(encoding="utf-8-sig")))


def katana_sections(text):
    """Read the effective stations from a Katana CAD handoff, before collective."""
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff"), newline=""), strict=True)
    required = {"radius_fraction", "chord_mm", "twist_deg"}
    headers = reader.fieldnames or []
    if not required.issubset(headers) or len(set(headers)) != len(headers):
        raise ValueError("Expected unique headers including radius_fraction, chord_mm, twist_deg")
    rows, offsets = [], False
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"Inconsistent CSV columns on line {reader.line_num}")
        try:
            values = {k: number(float(row[k]), k) for k in required.union(
                {"sweep_mm", "dihedral_mm", "thickness_ratio"}.intersection(row))}
        except ValueError as exc:
            raise ValueError(f"Invalid station on line {reader.line_num}") from exc
        offsets |= any(values.get(k, 0) != 0 for k in ("sweep_mm", "dihedral_mm"))
        rows.append((values["radius_fraction"], values["chord_mm"] / 1000, values["twist_deg"]))
    notes = ["KATANA projected stations only. Check radius, root cutout, blade count, collective and polar."]
    if offsets:
        notes.append("Nonzero sweep or dihedral omitted in the axisymmetric projection.")
    return sections_table(rows, 30), notes


def pyhyp_planform(text):
    """Read a rotor-generator .dat planform without loading airfoil files or code."""
    settings, rows = {}, []
    in_sections = False
    for line_no, raw in enumerate(text.lstrip("\ufeff").splitlines(), 1):
        tokens = raw.partition("#")[0].split()
        if not tokens:
            continue
        if not in_sections:
            if tokens[0].upper() == "SECTIONS":
                in_sections = True
            elif tokens[0] in {"R", "nBlades", "rootCut"}:
                if len(tokens) != 2 or tokens[0] in settings:
                    raise ValueError(f"Invalid or duplicate rotor setting on line {line_no}")
                settings[tokens[0]] = tokens[1]
            continue
        if len(tokens) != 5:
            raise ValueError(f"Expected r/R, chord, twist, LE_z and airfoil on line {line_no}")
        radius, chord, twist, _offset = (number(float(s), "section") for s in tokens[:4])
        rows.append((radius, chord, twist))
    if not in_sections or not {"R", "nBlades"} <= settings.keys():
        raise ValueError("Expected R, nBlades and SECTIONS in a rotor-generator .dat file")
    radius = number(float(settings["R"]), "R")
    blades = int(settings["nBlades"])
    rows = sections_table(rows, radius)
    cut = settings.get("rootCut", "auto")
    root = rows[0][0] if cut.lower() == "auto" else number(float(cut), "rootCut")
    if not 0.005 <= radius <= 30 or not 1 <= blades <= 12 or not 0 <= root <= 0.7:
        raise ValueError("Rotor radius, blade count or root cutout outside the Vortex range")
    notes = ["pyHyp rotor planform. Section angles include pitch. Additional collective reset to 0°.",
             "Mesh settings, leading-edge offsets and airfoil profiles omitted. Check the section polar."]
    if root < 0.05:
        notes.append("Minimum aerodynamic cutout raised to 0.05 R.")
    return dict(sections=rows, radius_m=radius, blade_count=blades, root_cutout=max(0.05, root),
                collective_deg=0, source_notes=notes, name="pyHyp rotor study")
