# Last modified: 20 December 2026
# tools/plot_solver_comparison.py: the plots of the solver comparison (#60),
# from the CSV files bench_solvers writes:
#
#   bench_solvers --csv out
#   python3 tools/plot_solver_comparison.py out
#
# writes out/comparison-accuracy.png (B: the error after 1 s against the time
# per frame; the explicit integrators, the implicit ones and the constraint
# and optimisation solvers side by side on one scale) and out/comparison-stretch.png (C: the
# largest stretch against the time per frame for the inextensible methods).
# Needs matplotlib.
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# the categorical slots, in their fixed order, and the text inks
SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
TEXT, MUTED, GRID = "#191919", "#666666", "#e4e4e4"


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def series(rows, key, x, y, skip=lambda r: False):
    out = {}
    for r in rows:
        if skip(r):
            continue
        out.setdefault(r[key], []).append((float(r[x]), float(r[y])))
    return out


def style(ax, xlabel, ylabel):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.tick_params(colors=MUTED, labelsize=9)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#bbbbbb")


def lines(ax, data, names, labels=True):
    # one line per method in its slot; its name at its last point, or in a legend
    for k, name in enumerate(names):
        pts = sorted(data.get(name, []))
        if not pts:
            continue
        xs, ys = zip(*pts)
        c = SLOTS[k % len(SLOTS)]
        ax.plot(xs, ys, color=c, linewidth=2, marker="o", markersize=5, markeredgecolor="white", markeredgewidth=1.5, label=name)
        if labels:
            ax.annotate(name, (xs[-1], ys[-1]), xytext=(6, 0), textcoords="offset points", va="center", fontsize=9, color=TEXT)


def reference(ax, data, name):
    # a method from another panel, grey and dashed, for scale
    pts = sorted(data.get(name, []))
    if pts:
        xs, ys = zip(*pts)
        ax.plot(xs, ys, color="#9c9c9c", linewidth=1.5, linestyle="--", label=name + " (for scale)")


def legend(ax):
    leg = ax.legend(loc="lower left", fontsize=8.5, frameon=False, labelcolor=TEXT)
    return leg


def main(directory):
    b = read(os.path.join(directory, "b_same_springs.csv"))
    data = series(b, "method", "ms", "error", skip=lambda r: float(r["error"]) <= 0)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True, sharex=True)
    panels = [
        ("Explicit integrators", ["explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)", "semi-implicit Euler"], False),
        ("Implicit integrators", ["implicit Euler", "implicit Euler (CG to 1e-8)", "IMEX"], True),
        ("Constraint and optimisation solvers, 2 iterations a substep", ["XPBD", "VBD", "PD"], True),
    ]
    for ax, (title, names, scale) in zip(axes, panels):
        lines(ax, data, names, labels=False)
        if scale:
            reference(ax, data, "semi-implicit Euler")
        style(ax, "ms per 1/60 s frame (more substeps to the right)", "")
        ax.set_title(title, color=TEXT, fontsize=11, loc="left")
        legend(ax)
    axes[0].set_ylabel("RMS error after 1 s (m)", color=MUTED)
    fig.suptitle("Same springs, same equation: error against cost (bench_solvers, part B)", color=TEXT, fontsize=12, x=0.01, ha="left")
    fig.text(0.01, 0.005, "Hanging 20 × 20 cloth, undamped springs ks 500/500/600 N/m, against RK4 at 400 substeps. "
             "Verlet takes the same steps as semi-implicit Euler. The apps' implicit Euler stops its conjugate gradients at 0.001.",
             color=MUTED, fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(directory, "comparison-accuracy.png"), dpi=110, facecolor="white")

    c = read(os.path.join(directory, "c_stretch.csv"))
    data = series(c, "method", "ms", "stretch")
    data = {k: [(x, y * 100) for x, y in v] for k, v in data.items()}
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    lines(ax, data, ["PBD", "SBD", "AVBD", "ESIC"])
    style(ax, "ms per 1/60 s frame", "largest warp or weft stretch (%)")
    ax.set_xlim(right=ax.get_xlim()[1] * 2.5)
    ax.set_title("Stretch against cost (bench_solvers, part C)", color=TEXT, fontsize=12, loc="left")
    fig.text(0.01, 0.005, "Hanging 20 × 20 cloth, the third second. PBD and SBD: 5 to 100 iterations; AVBD: 10 to 40 substeps; "
             "ESIC: tolerance 10 % to 0.01 %.", color=MUTED, fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(directory, "comparison-stretch.png"), dpi=110, facecolor="white")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: plot_solver_comparison.py directory-with-the-csv-files")
        sys.exit(1)
    main(sys.argv[1])
