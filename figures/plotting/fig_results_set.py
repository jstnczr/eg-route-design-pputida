#!/usr/bin/env python3
"""Poster result figures for BIOL 349, drawn at the poster's printed size.

fig4_robustness.png    R1, R5, R6   carbon yield across the three sweeps
fig5_enzyme_cost.png   R4           protein cost, and how it splits across steps
fig6_consortium.png    R7           polymer carbon across both consortium strains

Each figure is 10.6 in wide, which is the printed width of its frame on the
48 x 36 in poster (1040 px at 96 px/in). Smallest type is 22 pt at that size,
so the figures stay readable next to the poster's 26 pt body text. The earlier
version of this script drew at 11 x 4 in with 12 pt type, which printed far too
small, and drew figures 7 and 8 at a 4.6 in square-ish aspect that did not fit
the frames.

    python figures/plotting/fig_results_set.py
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = HERE
while not os.path.isdir(os.path.join(ROOT, "results")):
    _parent = os.path.dirname(ROOT)
    if _parent == ROOT:
        raise SystemExit("no results/ directory found above " + HERE)
    ROOT = _parent
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures")

# palette taken from the poster's own design system
NATIVE = "#000000"       # native glycerate route
SACA = "#1d9e75"         # SACA, the poster's highlight green
WARN = "#d85a30"         # the poster's warning orange
GREY = "#c6cecd"
DARK = "#4a5452"
RAMP = ["#c6cecd", "#9aa5a3", "#717c7a", "#4a5452", "#2d3534", "#1a1f1e"]

BASE, ANNOT, TICK = 28, 24, 22
FRAME_W = 10.6

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": BASE,
    "axes.labelsize": BASE,
    "axes.titlesize": BASE,
    "axes.titleweight": "normal",
    "axes.titlelocation": "left",
    "legend.fontsize": ANNOT,
    "xtick.labelsize": TICK,
    "ytick.labelsize": TICK,
    "axes.linewidth": 1.6,
    "axes.edgecolor": "#000000",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 1.6,
    "ytick.major.width": 1.6,
    "xtick.major.size": 6,
    "ytick.major.size": 6,
    "legend.frameon": False,
    "savefig.dpi": 400,
    "savefig.bbox": "tight",
    "axes.grid": False,
})


def read(name):
    return pd.read_csv(os.path.join(RES, name))


def panel_letter(ax, letter, dx=-0.05, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", va="bottom", ha="right")


# ------------------------------------------------------------------ figure 4
def robustness():
    """R1, R5, R6: the yield gap under uptake, oxygen and nitrogen limitation."""
    up = read("05_uptake_sweep.csv")
    ox = read("06_oxygen_sweep.csv")
    ni = read("07b_nitrogen_both_routes.csv")

    upw = up[up.eg_uptake <= 70]          # the window R1 is assessed over
    oxw = ox[ox.o2_bound <= 100]          # 1000 and 100 give identical yields

    fig, axes = plt.subplots(1, 3, figsize=(FRAME_W, 4.45), sharey=True,
                             layout="constrained")

    def series(ax, pos, nat, sac):
        ax.plot(pos, nat, "o-", color=NATIVE, lw=2.6, ms=10, zorder=3)
        ax.plot(pos, sac, "s-", color=SACA, lw=2.6, ms=10, markeredgecolor=NATIVE,
                markeredgewidth=1.1, zorder=4)

    ax = axes[0]
    pos = np.arange(len(upw))
    series(ax, pos, 100 * upw.native_yield, 100 * upw.saca_yield)
    ax.set_xticks(pos)
    ax.set_xticklabels([("%g" % v) if i % 2 == 0 else ""
                        for i, v in enumerate(upw.eg_uptake)])
    ax.set_xlabel("Ethylene glycol")
    ax.set_ylabel("Carbon to mcl-PHA (%)")

    ax = axes[1]
    ox_x = sorted(oxw.o2_bound.unique(), reverse=True)
    nat = [100 * oxw[(oxw.o2_bound == x) & (oxw.route == "native")].pha_yield.iloc[0]
           for x in ox_x]
    sac = [100 * oxw[(oxw.o2_bound == x) & (oxw.route == "SACA")].pha_yield.iloc[0]
           for x in ox_x]
    sec = [oxw[(oxw.o2_bound == x) & (oxw.route == "native")].glycolate_secretion.iloc[0]
           for x in ox_x]
    pos = np.arange(len(ox_x))
    series(ax, pos, nat, sac)
    leak = [i for i, s in enumerate(sec) if s > 0]
    ax.plot([pos[i] for i in leak], [nat[i] for i in leak], "o", ms=19,
            markerfacecolor="none", markeredgecolor=WARN, markeredgewidth=3.0, zorder=5)
    ax.set_xticks(pos)
    ax.set_xticklabels([("%g" % x) for x in ox_x])
    ax.set_xlabel("Oxygen")

    ax = axes[2]
    pos = np.arange(len(ni))
    series(ax, pos, 100 * ni.native_yield, 100 * ni.saca_yield)
    ax.set_xticks(pos)
    ax.set_xticklabels([("%g" % v) for v in ni.nh4_bound])
    ax.set_xlabel("Ammonium")

    handles = [
        mlines.Line2D([], [], marker="o", ms=10, lw=2.6, color=NATIVE),
        mlines.Line2D([], [], marker="s", ms=10, lw=2.6, color=SACA,
                      markeredgecolor=NATIVE, markeredgewidth=1.1),
        mlines.Line2D([], [], marker="o", ms=13, lw=0, markerfacecolor="none",
                      markeredgecolor=WARN, markeredgewidth=2.6),
    ]
    for ax, letter in zip(axes, "abc"):
        ax.set_ylim(0, 74)
        ax.set_yticks([0, 20, 40, 60])
        ax.margins(x=0.10)
        panel_letter(ax, letter, dx=-0.04, dy=1.02)

    # one key for all three panels, above them, so no panel carries a legend box
    fig.legend(handles, ["Native", "SACA", "glycolate leak"],
               loc="outside upper center", ncol=3, handlelength=1.3,
               handletextpad=0.5, columnspacing=2.4,
               labelcolor=[NATIVE, NATIVE, WARN], fontsize=ANNOT)
    fig.supxlabel("uptake bound (mmol gDW$^{-1}$ h$^{-1}$)", fontsize=ANNOT)

    path = os.path.join(OUT, "fig4_robustness.png")
    fig.savefig(path)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ figure 5
def enzyme_cost():
    """R4: total protein cost, and the share of it carried by each step."""
    short = {"Native glycerate": "Native", "SAGA (Ara5P)": "SAGA",
             "SACA": "SACA", "BHAC": "BHAC"}
    ec = read("04_enzyme_cost.csv")
    ec["name"] = ec.route.map(short)
    ec = ec.sort_values("point_estimate").reset_index(drop=True)
    cb = read("04_cost_breakdown.csv")
    cb["name"] = cb.route.map(short)

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(FRAME_W, 4.75), layout="constrained",
                                   gridspec_kw={"width_ratios": [1, 1.25]})

    y = np.arange(len(ec))
    cols = [WARN if n == "SACA" else DARK for n in ec.name]
    for i, r in ec.iterrows():
        axL.plot([r.mc_p5, r.mc_p95], [i, i], "-", color=cols[i], lw=3.0,
                 zorder=2, solid_capstyle="butt")
        for xe in (r.mc_p5, r.mc_p95):
            axL.plot([xe, xe], [i - 0.16, i + 0.16], "-", color=cols[i], lw=3.0, zorder=2)
    axL.scatter(ec.point_estimate, y, s=300, c=cols, edgecolor=NATIVE,
                linewidth=1.4, zorder=4)
    axL.set_xscale("log")
    axL.set_xlim(0.05, 400)
    axL.set_xticks([0.1, 1, 10, 100])
    axL.set_xticklabels(["0.1", "1", "10", "100"])
    axL.set_yticks(y)
    axL.set_yticklabels(ec.name)
    axL.set_ylim(-0.6, len(ec) - 0.4)
    axL.set_xlabel("Protein cost (a.u.)")
    axL.invert_yaxis()
    panel_letter(axL, "a", dx=-0.30, dy=1.03)

    order = ["Native", "SAGA", "BHAC", "SACA"]
    for j, nm in enumerate(order):
        sub = cb[cb.name == nm].sort_values("share_pct", ascending=False)
        sub = sub.reset_index(drop=True)
        left = 0.0
        for k, r in sub.iterrows():
            colour = WARN if (nm == "SACA" and k == 0) else RAMP[min(k, len(RAMP) - 1)]
            axR.barh(j, r.share_pct, left=left, height=0.62, color=colour,
                     edgecolor="#ffffff", linewidth=1.6, zorder=3)
            if r.share_pct >= 22:
                axR.text(left + r.share_pct / 2, j, r.step, ha="center", va="center",
                         color="#ffffff", fontsize=TICK, fontweight="bold", zorder=4)
            left += r.share_pct
    axR.set_yticks(range(len(order)))
    axR.set_yticklabels(order)
    axR.set_ylim(-0.6, len(order) - 0.4)
    axR.invert_yaxis()
    axR.set_xlim(0, 100)
    axR.set_xticks([0, 25, 50, 75, 100])
    axR.set_xlabel("Share of that cost (%)")
    panel_letter(axR, "b", dx=-0.17, dy=1.03)

    path = os.path.join(OUT, "fig5_enzyme_cost.png")
    fig.savefig(path)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ figure 6
def consortium():
    """R7: polymer carbon from both strains, native route against SACA."""
    co = read("08_consortium.csv")
    cc = {r.strain: r.polymer_carbon_mmolC_gDW_h for _, r in co.iterrows()}
    tpa = cc["terephthalate (on PCA)"]
    egn = cc["ethylene glycol, native"]
    egs = cc["ethylene glycol, SACA"]
    tot_n, tot_s = tpa + egn, tpa + egs
    gain = 100 * (tot_s - tot_n) / tot_n

    fig, ax = plt.subplots(figsize=(FRAME_W, 4.75), layout="constrained")
    yy = [0, 1]
    ax.barh(yy, [tpa, tpa], height=0.55, color=GREY, edgecolor=NATIVE, linewidth=1.4,
            zorder=3, label="Terephthalate strain")
    ax.barh(yy, [egn, egs], left=[tpa, tpa], height=0.55, color=[NATIVE, SACA],
            edgecolor=NATIVE, linewidth=1.4, zorder=3, label="Ethylene glycol strain")
    for j, t in zip(yy, [tot_n, tot_s]):
        ax.text(t + 0.7, j, "%.1f" % t, va="center", ha="left", fontsize=ANNOT)
    ax.plot([29.0, 30.3, 30.3, 29.0], [0, 0, 1, 1], "-", color=SACA, lw=2.4, zorder=4)
    ax.text(31.3, 0.5, "+%.1f%%" % gain, va="center", ha="left", color=SACA,
            fontweight="bold", fontsize=BASE)
    ax.set_yticks(yy)
    ax.set_yticklabels(["Native", "SACA"])
    ax.invert_yaxis()
    ax.set_ylim(-0.6, 1.6)
    ax.set_xlim(0, 38)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("Consortium polymer carbon (mmol C gDW$^{-1}$ h$^{-1}$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2,
              handlelength=1.3, handletextpad=0.5, columnspacing=2.2, fontsize=TICK)

    path = os.path.join(OUT, "fig6_consortium.png")
    fig.savefig(path)
    plt.close(fig)
    return path


if __name__ == "__main__":
    from PIL import Image
    for fn in (robustness, enzyme_cost, consortium):
        p = fn()
        w, h = Image.open(p).size
        print("wrote %-34s %d x %d px  (%.2f x %.2f in at 400 dpi)"
              % (os.path.relpath(p, ROOT), w, h, w / 400, h / 400))
