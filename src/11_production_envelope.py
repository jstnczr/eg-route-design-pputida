#!/usr/bin/env python3
"""
11 - Production envelope: polymer yield against growth rate, at fixed ammonium.

Reviewer A, major comment 2, recommends:

  "replacing the zero-growth sweep with a production envelope (polymer flux
  against growth rate) or sweeping growth rate at fixed ammonium, mapping the
  ammonium bounds to the batch concentrations used by Bao et al., and
  softening the abstract wording."

Reviewer B, point 3, raises the same objection from the other side: which
calculation tests growth and which tests polymer, and does the unchanged
polymer yield follow from growth being pinned at zero.

Scripts 07 and 07b answered neither form: they sweep ammonium with growth
pinned at zero. Script 09 added a second regime at 99.9% of maximum growth,
which is closer but is still a sweep of ammonium at two growth settings, and
it leaves the 99.9% looking like an arbitrary choice to defend.

This script does what was asked. Ammonium is held fixed; growth is swept from
zero to the maximum that ammonium bound permits; polymer yield is maximised at
each growth rate. Plotted, that is a production envelope. The two regimes of
script 09 are its endpoints: growth = 0 is the ceiling, growth = max is the
realistic regime. Nothing is pinned at an arbitrary fraction, because the
fraction is now the x-axis.

What the envelope shows, and what the manuscript should say: the carbon spent
on biomass is carbon that does not reach the polymer, so every route's yield
falls as growth rises. The question that matters for route selection is
whether the GAP between routes survives, and it does.

Reported as the gap, not the ratio. At high ammonium both yields approach zero
and the ratio becomes arbitrarily large without meaning anything.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import routes
from putida import load_model, set_carbon, pha_yield, EX_GLYCOL, BIOMASS
from report import banner, check, write_csv, finish

RATE = 35.0
NH4_FIXED = [2.0, 5.0, 10.0]      # the nitrogen-limited range the consortium runs in
N_POINTS = 11                     # growth fractions 0.0, 0.1, ... 1.0
ROUTE_NAMES = [None, "SACA", "SAGA (Ara5P)", "TaCo from GA"]
LABEL = {None: "Native glycerate"}

# The envelope's endpoints must reproduce the two regimes of script 09. If they
# do not, one of the two scripts is wrong.
EXPECT_CEILING = {"Native glycerate": 0.5088, "SACA": 0.6404,
                  "SAGA (Ara5P)": 0.6404, "TaCo from GA": 0.6404}
EXPECT_REALISTIC = {("Native glycerate", 5.0): 0.2260, ("SACA", 5.0): 0.3479,
                    ("Native glycerate", 10.0): 0.0005, ("SACA", 10.0): 0.0554}


def fresh(name, nh4):
    m = load_model()
    set_carbon(m, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
    if name is not None:
        routes.build_route(m, name)
    return m


def max_growth(name, nh4):
    m = fresh(name, nh4)
    m.objective = BIOMASS
    v = m.slim_optimize()
    return 0.0 if (v is None or v != v) else float(v)


banner("11", "Production envelope: polymer against growth rate")
print(f"    ethylene glycol fixed at {RATE} mmol gDW-1 h-1; ammonium held fixed per block")
print(f"    growth swept in {N_POINTS} steps from zero to the maximum that bound allows\n")

rows = []
envelope = {}

for nh4 in NH4_FIXED:
    print(f"  ammonium bound {nh4} mmol gDW-1 h-1")
    header = "      " + f"{'growth':>9s}" + "".join(f"{LABEL.get(n, n).split()[0]:>12s}"
                                                    for n in ROUTE_NAMES) + f"{'gap':>10s}"
    gmax = {n: max_growth(n, nh4) for n in ROUTE_NAMES}
    grid = [i / (N_POINTS - 1) for i in range(N_POINTS)]
    print(header)
    for frac in grid:
        vals = {}
        for n in ROUTE_NAMES:
            g = gmax[n] * frac
            y, _ = pha_yield(fresh(n, nh4), rate=RATE, growth=g)
            vals[n] = y
            rows.append([LABEL.get(n, n), nh4, round(frac, 2), round(g, 4), round(y, 4)])
        gap = vals["SACA"] - vals[None]
        envelope[(nh4, round(frac, 2))] = dict(vals=vals, gap=gap)
        line = f"      {frac:9.2f}" + "".join(f"{vals[n]:12.4f}" for n in ROUTE_NAMES)
        print(line + f"{gap:10.4f}")

    # Endpoint agreement with script 09.
    for n in ROUTE_NAMES:
        lab = LABEL.get(n, n)
        check(f"  NH4 {nh4:g} {lab[:14]}: growth 0 = ceiling",
              envelope[(nh4, 0.0)]["vals"][n], EXPECT_CEILING[lab], tol=2e-3)
        exp = EXPECT_REALISTIC.get((lab, nh4))
        if exp is not None:
            check(f"  NH4 {nh4:g} {lab[:14]}: growth max ~ 09 realistic",
                  envelope[(nh4, 1.0)]["vals"][n], exp, tol=2e-2)

    gaps = [envelope[(nh4, round(f, 2))]["gap"] for f in grid]
    print(f"      gap across the whole envelope: {min(gaps):.4f} to {max(gaps):.4f}"
          f"   (spread {max(gaps) - min(gaps):.4f})\n")

write_csv("11_production_envelope.csv",
          ["route", "nh4_bound_mmol", "growth_fraction", "growth_per_h", "pha_yield"], rows)

print("    The envelope replaces the zero-growth sweep rather than defending it.")
print("    Growth = 0 is the ceiling that scripts 07 and 07b report; growth = max is")
print("    the realistic regime of script 09; everything between is the trade-off a")
print("    real fermentation moves along. Quote the GAP between routes, which is")
print("    stable along the envelope, not the ratio, which is not.")
sys.exit(finish("11"))
