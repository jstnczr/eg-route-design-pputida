"""Figure 5 for the poster: carbon yield against ethylene glycol uptake rate.

Reads results/05_uptake_sweep.csv and writes figures/uptake_sweep.png at a size
and resolution suited to a 48 x 36 inch poster.

The 100 mmol/gDW/h point is deliberately excluded. The gain jumps to 63 per cent
there, but for a different reason: the native route consumes oxygen at the
glycolate oxidation step and becomes oxygen-limited. Plotting it unmarked would
overstate the stoichiometric advantage this figure is about.

    python figures/plotting/fig5_uptake_sweep.py
"""

import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))

# Walk up until results/ is found, so the script runs from src/ or
# figures/plotting/ without the path being hard-coded to one depth.
ROOT = HERE
while not os.path.isdir(os.path.join(ROOT, "results")):
    _parent = os.path.dirname(ROOT)
    if _parent == ROOT:
        raise SystemExit("no results/ directory found above " + HERE)
    ROOT = _parent

SRC = os.path.join(ROOT, "results", "05_uptake_sweep.csv")
OUT = os.path.join(ROOT, "figures", "uptake_sweep.png")

MAX_RATE = 70.0          # points above this are oxygen-limited, see docstring
NATIVE = "#888780"
SACA = "#639922"
INK = "#222222"

FIG_W_IN = 10.5          # the column width this figure occupies on the poster
FIG_H_IN = 4.8
DPI = 300                # 10.5 in at 300 dpi = 3150 px across


def load(path):
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh)]
    kept = [r for r in rows if float(r["eg_uptake"]) <= MAX_RATE]
    x = [float(r["eg_uptake"]) for r in kept]
    native = [float(r["native_yield"]) for r in kept]
    saca = [float(r["saca_yield"]) for r in kept]
    gain = [float(r["gain_pct"]) for r in kept]
    return x, native, saca, gain


def main():
    x, native, saca, gain = load(SRC)

    fig, ax = plt.subplots(figsize=(FIG_W_IN, FIG_H_IN), dpi=DPI)

    ax.fill_between(x, native, saca, color=SACA, alpha=0.14, linewidth=0)
    ax.plot(x, native, color=NATIVE, linewidth=3.0, marker="o", markersize=9,
            solid_capstyle="round", zorder=3)
    ax.plot(x, saca, color=SACA, linewidth=3.8, marker="o", markersize=10,
            solid_capstyle="round", zorder=4)

    ax.set_xlim(0, 75)
    ax.set_ylim(0, 0.70)
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_xticks([0, 20, 40, 60])
    ax.tick_params(labelsize=20, length=6, width=1.2, colors=INK)
    ax.set_xlabel("ethylene glycol uptake (mmol gDW$^{-1}$ h$^{-1}$)",
                  fontsize=21, color=INK, labelpad=12)
    ax.set_ylabel("carbon yield to mcl-PHA", fontsize=21, color=INK, labelpad=12)

    ax.grid(axis="y", color="#DDDDDD", linewidth=1.0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
        ax.spines[side].set_linewidth(1.2)

    mid = (min(native) + max(saca)) / 2
    ax.text(38, mid, f"gain {min(gain):.1f} to {max(gain):.1f}%",
            fontsize=21, color=INK, ha="center", va="center")

    ax.text(x[-1] + 1.6, saca[-1], "SACA", fontsize=22, color=SACA,
            va="center", fontweight="bold")
    ax.text(x[-1] + 1.6, native[-1], "native", fontsize=22, color="#666660",
            va="center")

    fig.tight_layout(pad=1.2)
    fig.savefig(OUT, dpi=DPI, facecolor="white")
    print(f"wrote {OUT}")
    print(f"  {len(x)} points, {x[0]:g} to {x[-1]:g} mmol/gDW/h")
    print(f"  gain {min(gain):.2f} to {max(gain):.2f} per cent")
    print(f"  {int(FIG_W_IN * DPI)} x {int(FIG_H_IN * DPI)} px")


if __name__ == "__main__":
    main()
