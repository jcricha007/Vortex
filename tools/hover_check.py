"""Reproduce the three 1250 rpm comparisons, optionally writing a plotted overview."""
import argparse
import os
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from vortex.case import Case
from vortex.measure import HOVER, plan
from vortex.solver import Run

# NASA TM-81232, legends to Figs. 3, 4, 5. See docs/verification.md.
MEASURED = {int(r["collective_deg"]):r["measured"] for r,_ in plan(
    Case.read(HOVER.with_name("hover.json")), HOVER.read_text(encoding="utf-8"))}


def plot(path, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    dark, base, text, muted = "#0b131e", "#101e2c", "#f2f6fa", "#acbdcc"
    teal, gold = "#56e4c5", "#ffc475"
    plt.rcParams.update({
        "figure.facecolor": dark, "axes.facecolor": base, "text.color": text,
        "axes.labelcolor": muted, "xtick.color": muted, "ytick.color": muted,
        "axes.edgecolor": "#314154", "axes.titleweight": "bold", "font.size": 11,
    })
    fig = plt.figure(figsize=(14, 7.2))
    fig.text(.056, .924, "VORTEX", fontsize=16, fontweight="bold", color=teal)
    fig.text(.18, .924, "Caradonna–Tung hover", fontsize=17, fontweight="bold")
    fig.text(.955, .924, "1,250 rpm    /    Two blades    /    16 cells per radius", ha="right", color=muted)
    field = runs[8]["field"]
    case = runs[8]["case"]
    z = np.array(field["z_m"]) / case["radius_m"]
    r = np.array(field["r_m"]) / case["radius_m"]
    u, v = (np.asarray(field[k]) for k in ("axial_m_s", "radial_m_s"))
    r = np.r_[-r[::-1], r]
    u, v = np.vstack((u[::-1], u)), np.vstack((-v[::-1], v))
    ax = fig.add_axes([.055, .428, .9, .406])
    ax.set_title("Axial velocity at 8° collective", loc="left", pad=11)
    ax.set_title("m/s", loc="right", pad=11, color=muted, fontweight="normal")
    colors = LinearSegmentedColormap.from_list("wake", [
        (0, "#935595"), (.2, "#102037"), (.45, "#125e95"), (.65, "#10a5ad"),
        (.82, "#70dfb0"), (1, "#fec263")])
    field_image = ax.pcolormesh(z, r, u, shading="nearest", vmin=-3.5, vmax=14, cmap=colors)
    ax.streamplot(z, r, u, v, color="#e9f4ff88", linewidth=.68, density=(2.4, 1.3),
                  arrowsize=.74, arrowstyle="->")
    for sign in [-1, 1]:
        ax.plot([0, 0], [sign*runs[8]["summary"]["active_root_fraction"], sign],
                color="white", linewidth=2.6)
    ax.set(xlim=(-2.1, 5.5), ylim=(-1.3, 1.3), ylabel="r / R", xlabel="Axial distance   z / R")
    ax.set_aspect("equal", adjustable="box")
    ax.set_position([.068, .43, .747, .407])
    bar = fig.colorbar(field_image, cax=fig.add_axes([.815, .46, .011, .345]), ticks=[-3, 0, 3, 6, 9, 12])
    bar.ax.tick_params(length=2)
    stats = runs[8]["summary"]
    for i, (label, val) in enumerate([
        ("Thrust", f"{stats['thrust_N']:.1f} N"),
        ("Torque", f"{stats['torque_Nm']:.2f} N m"),
        ("Power", f"{stats['shaft_power_W']/1000:.2f} kW"),
    ]):
        fig.text(.869, .762 - i*.126, label, fontsize=11, color=muted)
        fig.text(.869, .719 - i*.126, val, fontsize=14, fontweight="bold")
    load = fig.add_axes([.068, .103, .367, .196])
    load.set_title("Thrust per unit span at 8°", loc="left", pad=10, fontsize=12)
    data = runs[8]["rings"]
    load.plot(data["r_over_R"], data["dT_dr_N_m"], color=teal, marker="o", ms=4, lw=2)
    load.set(xlim=(0, 1), xlabel="Radius   r / R", ylabel="N/m")
    load.set_ylim(bottom=0)
    compare = fig.add_axes([.531, .103, .408, .196])
    compare.set_title("Thrust coefficient", loc="left", pad=10, fontsize=12)
    x = np.arange(len(MEASURED))
    compare.bar(x-.17, list(MEASURED.values()), width=.34, color=gold, label="NASA")
    compare.bar(x+.17, [r["summary"]["CT"] for r in runs.values()], width=.34, color=teal, label="Vortex")
    compare.set_xticks(x, [str(k)+"°" for k in MEASURED])
    compare.set(xlabel="Collective pitch", ylim=(0,.0095))
    compare.legend(loc="upper left", frameon=False, ncols=2, fontsize=10)
    for axis in [load,compare]:
        axis.set_axisbelow(True)
        axis.grid(axis="y", alpha=.14)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plot", type=Path, help="optional PNG destination, requires Matplotlib")
    args = p.parse_args()
    if args.plot and args.plot.exists():
        p.error("Choose a new plot path")
    case = Case.read(Path(__file__).resolve().parents[1] / "examples" / "hover.json")
    runs = {}
    print("pitch_deg,measured_CT,computed_CT,bias_percent,steps,converged")
    for pitch, ref in MEASURED.items():
        runs[pitch] = Run(replace(case, collective_deg=pitch)).solve()
        s = runs[pitch]["summary"]
        print(f"{pitch},{ref:.5f},{s['CT']:.8f},{100*(s['CT']/ref-1):+.2f},"
              f"{s['steps']},{s['converged']}", flush=True)
    if not all(r["summary"]["converged"] for r in runs.values()):
        return 2
    if args.plot:
        plot(args.plot, runs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
