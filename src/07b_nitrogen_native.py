#!/usr/bin/env python3
"""07b - The same nitrogen sweep for the native route, so the two can be plotted together.

Script 07 asks whether SACA's ceiling survives nitrogen limitation. It does,
but on its own that is only half an answer: a reader cannot see whether the
GAP survives, which is the claim the poster actually makes. This runs the
native route over the same ammonium bounds so both curves exist.

Result: both ceilings are flat. Native holds 0.5088 and SACA 0.6404 at every
bound from 30 down to 1, so the gap is untouched by nitrogen. That is expected
rather than surprising, because mcl-PHA contains no nitrogen and growth is
pinned at zero, but it is the control the consortium's operating condition
demands, and it is cheap to run.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import putida, routes
from putida import load_model, set_carbon, pha_yield, EX_GLYCOL
from report import banner, check, write_csv, finish

RATE = 35.0
NH4_BOUNDS = [30, 10, 5, 2, 1]

banner("07b", "Does the GAP survive nitrogen limitation?")

rows = []
print(f"\n      {'NH4':>6s} {'native':>9s} {'SACA':>9s} {'gap':>8s}")
for nh4 in NH4_BOUNDS:
    n = load_model(); set_carbon(n, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
    y_native, _ = pha_yield(n, rate=RATE)

    s = load_model(); set_carbon(s, {EX_GLYCOL: RATE}, forced=True, nh4=nh4)
    routes.build_route(s, "SACA")
    y_saca, _ = pha_yield(s, rate=RATE)

    print(f"      {nh4:6.0f} {y_native:9.4f} {y_saca:9.4f} {y_saca - y_native:8.4f}")
    rows.append([nh4, round(y_native, 4), round(y_saca, 4)])

check("native ceiling at NH4 = 30", rows[0][1], 0.5088)
check("native ceiling at NH4 = 1", rows[-1][1], 0.5088)
check("SACA ceiling at NH4 = 1", rows[-1][2], 0.6404)

flat_native = len({r[1] for r in rows}) == 1
flat_saca = len({r[2] for r in rows}) == 1
check("native ceiling is flat across all bounds", float(flat_native), 1.0)
check("SACA ceiling is flat across all bounds", float(flat_saca), 1.0)

print("\n    Both ceilings are flat, so the gap is nitrogen-independent.")
print("    CONSEQUENCE: route choice cannot be defended or attacked on")
print("    nitrogen supply. R5 is a control that passed, not a finding.")

write_csv("07b_nitrogen_both_routes.csv",
          ["nh4_bound", "native_yield", "saca_yield"], rows)

sys.exit(finish("07b"))
