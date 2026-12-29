"""Generate a traceable polar grid using an optional local NeuralFoil install."""
import argparse
import csv
import hashlib
from importlib.metadata import version
from pathlib import Path

import numpy as np

from vortex.polars import HEADER, read_grid


def generate(provider, filename, levels, angles, model):
    rows = []
    for re in levels:
        aero = provider.get_aero_from_dat_file(filename=str(filename), alpha=np.array(angles),
                                               Re=re, model_size=model)
        values = [np.asarray(aero[k]).ravel() for k in ("CL", "CD", "analysis_confidence")]
        rows.extend((0, re, 0, a, cl, cd, conf) for a, cl, cd, conf in zip(angles, *values, strict=True))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("airfoil", type=Path)
    p.add_argument("--re", type=float, nargs="+", required=True)
    p.add_argument("--model", default="large")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        import neuralfoil as nf
    except ImportError:
        p.error("Install the optional neuralfoil package in the active environment")
    rows = generate(nf, args.airfoil, args.re, range(-20, 21), args.model)
    import io
    buf = io.StringIO()
    csv.writer(buf).writerows([HEADER + ["confidence"], *rows])
    source = (f"NeuralFoil {version('neuralfoil')} {args.model}, section SHA256 "
              + hashlib.sha256(args.airfoil.read_bytes()).hexdigest())
    read_grid(buf.getvalue(), source)
    if args.out.exists() or args.out.with_suffix(".source.txt").exists():
        p.error("Choose new output paths")
    args.out.write_text(buf.getvalue(), encoding="utf-8", newline="")
    args.out.with_suffix(".source.txt").write_text(source, encoding="utf-8")
