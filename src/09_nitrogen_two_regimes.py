#!/usr/bin/env python3
"""
09 - Nitrogen limitation under two regimes, for every route that survives R1.

This supersedes the nitrogen result reported from scripts 07 and 07b, which
swept ammonium with growth pinned at zero. Both reviewers objected to that,
independently and in almost the same words:

  Reviewer A, major 2: "At zero growth the nitrogen demand of biomass is not
  in play, so a yield ceiling that is unchanged as ammonium falls (R5) is
  guaranteed by the regime rather than demonstrated."

  Reviewer B, point 3: "Since growth is already prevented during the polymer
  calculation, the unchanged yield may partly follow from how the model is
  set up... It does not, by itself, establish that the engineered strain
  would maintain its performance during nitrogen limitation."

They are right, and the flat line in 07 should be reported as a ceiling and
nothing more. This script keeps that ceiling and adds the regime the objection
asks for. For each ammonium bound:

  CEILING    growth pinned at zero, polymer maximised.
             The most carbon that could reach polymer. Says nothing about
             whether a growing cell gets there.

  REALISTIC  growth maximised under the ammonium bound, then pinned at 99.9%
             of that maximum, polymer maximised on what is left.
             Reviewer A major 2 asks for "sweeping growth rate at fixed
             ammonium"; this is that sweep taken at the growth rate the
             nitrogen bound actually permits.

Pinning at 99.9% rather than 100% leaves the solver a sliver of carbon to work
with. At exactly 100% the polymer optimum is degenerate.

The two regimes answer different questions and the manuscript must keep them
apart. The ceiling is flat because mcl-PHA contains no nitrogen. The realistic
curve is not flat at all, and it is the one that supports the claim the
abstract wants to make.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import putida, routes
from putida import load_model, set_carbon, pha_yield, EX_GLYCOL, BIOMASS
from report import banner, check, write_csv, finish

RATE = 35.0
NH4_BOUNDS = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]
# Every route that passes R1, plus the native baseline. Reviewer A major 1
# asked for R5 to R8 to be evaluated for all survivors, not only SACA.
ROUTE_NAMES = [None, "SACA", "SAGA (Ara5P)", "TaCo from GA"]
LABEL = {None: "Native glycerate"}

# Spot checks against the values this analysis produced when it was run as a
# one-off in audit/tools/. Promoting it into the pipeline must not change them.
EXPECT = {
    ("Native glycerate", 10.0, "ceiling"):   (0.8435, 0.5088),
    ("Native glycerate", 10.0, "realistic"): (0.8435, 0.0005),
    ("SACA", 30.0, "ceiling"):               (1.0275, 0.6404),
    ("SACA", 10.0, "realistic"):             (0.9395, 0.0554),
    ("SACA", 2.0, "realistic"):              (0.1879, 0.5234),
}


def max_growth(model):
    model.objective = BIOMASS
    v = model.slim_optimize()
    return 0.0 if (v is None or v != v) else float(v)


banner("09", "Nitrogen limitation: ceiling against realistic regime")
rows = []

for name in ROUTE_NAMES:
    label = LABEL.get(name, name)
    print(f"\n  {label}")
    print(f"      {'NH4':>6s}  {'growth max':>10s}  {'ceiling':>9s}  {'realistic':>9s}")
    for nh4 in NH4_BOUNDS:
        m = load_model()
        set_carbon(m, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
        if name is not None:
            routes.build_route(m, name)
        gmax = max_growth(m)

        c = load_model()
        set_carbon(c, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
        if name is not None:
            routes.build_route(c, name)
        y_ceiling, _ = pha_yield(c, rate=RATE, growth=0.0)

        r = load_model()
        set_carbon(r, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
        if name is not None:
            routes.build_route(r, name)
        y_real, _ = pha_yield(r, rate=RATE, growth=gmax * 0.999)

        print(f"      {nh4:6.1f}  {gmax:10.4f}  {y_ceiling:9.4f}  {y_real:9.4f}")
        rows.append([label, nh4, round(gmax, 4), round(y_ceiling, 4), round(y_real, 4)])

        for mode, val in (("ceiling", y_ceiling), ("realistic", y_real)):
            exp = EXPECT.get((label, nh4, mode))
            if exp is not None:
                check(f"  {label[:16]} NH4 {nh4:g} {mode}: growth", gmax, exp[0], tol=2e-3)
                check(f"  {label[:16]} NH4 {nh4:g} {mode}: yield", val, exp[1], tol=2e-3)

write_csv("09_nitrogen_two_regimes.csv",
          ["route", "nh4_bound_mmol", "growth_max_per_h",
           "yield_ceiling", "yield_realistic"], rows)

print("\n    Read the two columns against each other. The ceiling does not move,")
print("    because mcl-PHA contains no nitrogen and nothing is being built. The")
print("    realistic column falls as ammonium rises, because growth takes the")
print("    carbon first. The gap between routes survives in the realistic")
print("    column, which is the claim the zero-growth sweep could not support.")
sys.exit(finish("09"))
