#!/usr/bin/env python3
"""
04b - What does the SACA cost result actually depend on?

Reviewer A, major comment 3, asked four things of the enzyme cost result. This
script answers three of them; the fourth, rank probabilities, is in 04.

  (a) Re-run the ranking with ACPS at the 10 /s default, to test rather than
      assert the explanation for the disagreement with Feigis and Mahadevan.
  (b) Compute the turnover number at which SACA matches the cheapest route.
  (c) Report the required ACPS level as a fraction of cell protein.

(c) is the one that changes how the result should be read. The enzyme cost
criterion reports arbitrary units, which nobody can sanity-check. Converting
to mmol of enzyme per gram dry weight needs only the flux, the turnover number
and the two efficiency terms, all of which the cost model already computes:

    E = v / (kcat * eta_thermo * eta_sat)        mmol enzyme / gDW

Converting that to grams needs a subunit mass, which data/kinetics.csv does
not carry, so this script sweeps a range and reports the whole range rather
than picking one. Total cell protein in P. putida is roughly 0.5 g/gDW, which
is the line the result has to clear.

Each kcat in the sweep gets its own concentration optimisation. Cost is not
simply proportional to 1/kcat, because the optimiser moves the shared
concentration vector when one step gets cheaper.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from thermo import ROUTES, FIXED, dg0, mdf, load_cc
from ecm import load_kinetics, route_cost, optimise, step_efficiencies, KCAT_DEFAULT
from report import banner, check, write_csv, finish

ROUTE = "SACA"
STEP = "ACPS"
UPTAKE = 35.0            # mmol gDW-1 h-1 ethylene glycol, the base case of 02
MW_RANGE_KDA = (40, 60, 90, 110)
CELL_PROTEIN_G_PER_GDW = 0.5
KCAT_SWEEP = [0.05, 0.10, 0.16, 0.5, 1.0, 2.0, 5.0, 10.0, 31.0, 100.0]


def saca_total(kcat_acps, cc, kin_base):
    """SACA total cost with ACPS set to one turnover number, re-optimised."""
    kin = {k: dict(v) for k, v in kin_base.items()}
    kin[(ROUTE, STEP)]["kcat"] = kcat_acps
    steps = ROUTES[ROUTE]
    dgs = [dg0(cc, s) for _, s in steps]
    var = sorted({m for _, s in steps for m in s if m not in FIXED})
    var_idx = {m: i for i, m in enumerate(var)}
    _B, _pd, _lim, lnc_mdf, _vm = mdf(steps, dgs)
    lnc = optimise(steps, dgs, kin, ROUTE, np.array(lnc_mdf), var, var_idx)
    total, per = route_cost(steps, dgs, kin, ROUTE, lnc, var_idx)
    eff = step_efficiencies(steps, dgs, kin, ROUTE, lnc, var_idx)
    return total, dict(per), eff


def other_route_total(route, cc, kin):
    steps = ROUTES[route]
    dgs = [dg0(cc, s) for _, s in steps]
    var = sorted({m for _, s in steps for m in s if m not in FIXED})
    var_idx = {m: i for i, m in enumerate(var)}
    _B, _pd, _lim, lnc_mdf, _vm = mdf(steps, dgs)
    lnc = optimise(steps, dgs, kin, route, np.array(lnc_mdf), var, var_idx)
    return route_cost(steps, dgs, kin, route, lnc, var_idx)[0]


banner("04b", "What the SACA cost result depends on")
cc = load_cc()
kin, _missing = load_kinetics()
derived_kcat = kin[(ROUTE, STEP)]["kcat"]
derived_km = kin[(ROUTE, STEP)]["km"]
print(f"    ACPS as tabulated: kcat {derived_kcat} /s, Km {derived_km} mM")
print(f"    provenance: {kin[(ROUTE, STEP)]['source'][:70]}...\n")

# ------------------------------------------------- (c) what the cell must build
total_ref, per_ref, eff_ref = saca_total(derived_kcat, cc, kin)
e = eff_ref[STEP]
kcat_h = derived_kcat * 3600.0
enzyme_mmol = UPTAKE / (kcat_h * e["eta_thermo"] * e["eta_sat"])

print("  (c) Required ACPS level at the tabulated turnover number")
print(f"      flux through ACPS            {UPTAKE:10.2f} mmol/gDW/h")
print(f"      kcat                         {kcat_h:10.1f} /h")
print(f"      eta_thermo at the optimum    {e['eta_thermo']:10.4f}")
print(f"      eta_sat at the optimum       {e['eta_sat']:10.4f}"
      f"   (substrate {e['conc_mM']:.3f} mM against Km {e['km']} mM)")
print(f"      enzyme required              {enzyme_mmol:10.4f} mmol/gDW")
budget_rows = []
for mw in MW_RANGE_KDA:
    grams = enzyme_mmol * mw
    frac = grams / CELL_PROTEIN_G_PER_GDW
    print(f"        at {mw:3d} kDa subunit:  {grams:10.1f} g/gDW"
          f"   = {frac:9.0f}x the cell's entire protein budget")
    budget_rows.append([mw, round(grams, 2), round(frac, 1)])
print()
print("      The cell carries about 0.5 g protein per gDW in total, so at the")
print("      tabulated turnover number this flux is not reachable by any margin.")
print("      This is the 38.1 arbitrary units of script 04 in physical units; it")
print("      is not a new result, it is the same result made checkable.\n")
check("  ACPS required, mmol/gDW", enzyme_mmol, None)

# -------------------------------------------- (a) and (b) the turnover sweep
native_total = other_route_total("Native glycerate", cc, kin)
cheapest_name = min((r for r in ROUTES if r != ROUTE),
                    key=lambda r: other_route_total(r, cc, kin))
cheapest_total = other_route_total(cheapest_name, cc, kin)
print(f"  Reference totals: native {native_total:.4f}, "
      f"cheapest is {cheapest_name} at {cheapest_total:.4f}\n")

print("  (a) SACA total cost against ACPS turnover number")
sweep_rows = []
for k in KCAT_SWEEP:
    tot, per, _eff = saca_total(k, cc, kin)
    tag = ""
    if abs(k - derived_kcat) < 1e-9:
        tag = "  <- tabulated, derived not measured"
    if abs(k - KCAT_DEFAULT) < 1e-9:
        tag = "  <- the default Feigis and Mahadevan use"
    print(f"      kcat {k:8.2f} /s   SACA total {tot:10.4f}   "
          f"vs native {tot/native_total:8.2f}x   vs {cheapest_name} {tot/cheapest_total:8.2f}x{tag}")
    sweep_rows.append([k, round(tot, 4), round(tot / native_total, 3),
                       round(tot / cheapest_total, 3)])
print()

print("  (b) Turnover number at which SACA's protein cost matches another route")
cross_rows = []
for target_name, target in (("Native glycerate", native_total), (cheapest_name, cheapest_total)):
    f = lambda lk: saca_total(10 ** lk, cc, kin)[0] - target
    try:
        lo, hi = -2.0, 4.0
        if f(lo) * f(hi) > 0:
            raise ValueError("no sign change in the bracket")
        k_star = 10 ** brentq(f, lo, hi, xtol=1e-4)
        fold = k_star / derived_kcat
        print(f"      matches {target_name:18s} at kcat {k_star:9.2f} /s"
              f"   = {fold:7.0f}x the tabulated value")
        cross_rows.append([target_name, round(k_star, 3), round(fold, 1)])
        check(f"  kcat to match {target_name}", k_star, None)
    except Exception as exc:
        print(f"      matches {target_name:18s}: not bracketed ({exc})")
        cross_rows.append([target_name, "", ""])
print()
print("      This turns requirement R4 from a yes/no failure into a measurable")
print("      target: the route is worth building only if the measured turnover")
print("      number clears the native figure above. Note how close that figure")
print("      sits to the 10 /s default, which is why a framework using the")
print("      default ranks SACA well and this work does not.")

write_csv("04b_acps_protein_budget.csv",
          ["subunit_mass_kDa", "protein_g_per_gDW", "x_total_cell_protein"], budget_rows)
write_csv("04b_acps_kcat_sweep.csv",
          ["kcat_s", "saca_total_cost", "x_native", f"x_{cheapest_name.split()[0].lower()}"],
          sweep_rows)
write_csv("04b_acps_crossover.csv",
          ["matches_route", "kcat_s_required", "fold_over_tabulated"], cross_rows)
sys.exit(finish("04b"))
