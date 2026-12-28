"""Build a Reynolds-dependent propeller hypothesis from two DAT profiles."""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np

from .airfoil import _profile
from .campaign import PLANFORM, verified
from .polars import PolarGrid
from .propbench import geometry
from .sectionmodel import predict


def candidate(provider, folder, e63, clarky):
    """Hold the section assignment used by with_profiles fixed across all runs."""
    text = verified(PLANFORM, (folder/PLANFORM).read_text(encoding="utf-8-sig"))
    base = geometry(text, .254, 2, name="APC Slow Flyer 10x4.7 | UIUC Volume 1")
    levels = np.geomspace(2500., 160000., 13)
    re, angle = (a.ravel() for a in np.meshgrid(levels, np.arange(-36., 29.), indexing="ij"))
    notes = list(base.source_notes)
    rows = []
    for path, radii in ((e63, (base.root, .70)), (clarky, (.95, 1.))):
        raw = path.read_bytes()
        xy, _, _ = _profile(raw.decode("utf-8-sig"))
        cl, cd, conf = predict(provider, xy, re, angle, "medium", 9.)
        _, _, check = predict(provider, xy, re, angle, "small", 9.)
        notes.append(f"{radii[0]:g}–{radii[1]:g} R from {path.name} SHA256 {hashlib.sha256(raw).hexdigest()}")
        for r in radii:
            rows.extend((r, float(x), 0., float(a), float(l), float(d), float(q))
                        for x,a,l,d,q in zip(re, angle, cl, cd, np.minimum(conf, check), strict=True))
    label = (f"Computed | NeuralFoil {provider.__version__} medium, small confidence check, "
             "Ncrit 9, Mach zero. Assumed E63 through 70% R to Clark Y from 95% R.")
    grid = PolarGrid(dict(source=label, rows=rows)).data
    return replace(base, polar_grid=grid, source_notes=notes + [
        "APC airfoil assignment is approximate. Production revision and transition unknown."])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("e63", type=Path)
    p.add_argument("clarky", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        import neuralfoil as nf
        case = candidate(nf, args.folder, args.e63, args.clarky)
        with args.out.open("x", encoding="utf8") as f:
            json.dump(case.data(), f, allow_nan=False, indent=2)
        print(case.polar_grid["sha256"])
    except (OSError, ImportError, ValueError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
