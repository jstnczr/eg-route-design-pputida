#!/usr/bin/env python3
"""
12 - Carbon and electron accounting, and whether the native branch must be deleted.

Answers two reviewer comments that nothing else in the pipeline addresses.

Reviewer B, comment 1, asks whether the native reactions the model removes when
a route is added are planned changes to the strain or assumptions used in the
comparison, noting that "adding an enzyme does not automatically stop the
existing pathway from using the same substrate."

That is a test, not a matter of opinion. SACA is declared with
replaces=["GCALDD"], so building it deletes glycolaldehyde dehydrogenase. Part A
builds SACA WITHOUT that deletion, which is the construct Section 2.1 actually
describes: one enzyme added, nothing removed.

Reviewer A, minor comment 1, observes that removing a one-in-four carbon loss
should be worth about 33 per cent, that the reported gain is 25.9 per cent, and
asks us to verify that the native route also loses carbon at pyruvate
dehydrogenase. Parts B and C do the accounting. Part B reports every reaction
carrying flux that produces or consumes cytosolic CO2, so nothing is assumed
about which steps decarboxylate.

Note on Part B's sign column: a positive number means the reaction produces
co2_c and a negative one means it consumes co2_c. Consuming co2_c is not the
same as fixing carbon. CO2tpp is transport out of the cytosol and H2CO3D is
carbonic anhydrase; neither is a carboxylation. The carboxylations to look for
are the fatty-acid synthesis steps, which recover carbon the cell first spent
making malonyl-CoA.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import routes
from putida import (load_model, set_carbon, pha_yield, pha_carbon,
                    EX_GLYCOL, EX_O2, EX_CO2)
from report import banner, check, write_csv, finish

RATE = 35.0
CARBON_IN = RATE * 2          # ethylene glycol is C2
GAMMA_EG = 5.00               # degree of reduction per carbon, C2H6O2
GAMMA_PHA = 5.40              # per carbon of the 3-hydroxydecanoate repeat
TRANSPORT_OR_HYDRATION = ("CO2tpp", "CO2t", "H2CO3D", "HCO3E")
rows = []


def base():
    m = load_model()
    set_carbon(m, {EX_GLYCOL: RATE}, forced=True)
    return m


def saca_model(delete_native=True):
    m = base()
    if delete_native:
        routes.build_route(m, "SACA")
    else:
        routes.ROUTES["SACA"]["fn"](m)     # add the reactions, delete nothing
    return m


banner("12", "Carbon and electron accounting")

# ---------------------------------------------------------------- Part A
print("  A. Is the glycolaldehyde dehydrogenase deletion load-bearing?\n")

m_nat = base()
y_native, s_native = pha_yield(m_nat, rate=RATE)

m_del = saca_model(delete_native=True)
y_del, s_del = pha_yield(m_del, rate=RATE)

m_keep = saca_model(delete_native=False)
y_keep, s_keep = pha_yield(m_keep, rate=RATE)

gcaldd = abs(s_keep.fluxes.get("GCALDD", 0.0))
acps = abs(s_keep.fluxes.get("ACPS", 0.0))

print(f"      native glycerate route, nothing added      {y_native:.4f}")
print(f"      SACA as modelled, GCALDD deleted           {y_del:.4f}")
print(f"      SACA added, GCALDD left in place           {y_keep:.4f}")
print(f"\n      with both branches available:")
print(f"        glycolaldehyde dehydrogenase carries     {gcaldd:.3f}")
print(f"        acetyl-phosphate synthase carries        {acps:.3f}")
print(f"\n      -> The deletion changes nothing for SACA. Offered both branches,")
print("         the optimiser sends all glycolaldehyde through ACPS and leaves")
print("         the native dehydrogenase at zero. The removals are modelling")
print("         hygiene, needed for the other routes and for control 2, not a")
print("         knockout this strain requires.")
print("\n         Caveat for the manuscript: this is an FBA optimum, which assumes")
print("         the cell distributes flux optimally. It does not predict how the")
print("         two enzymes would split glycolaldehyde kinetically in a real")
print("         strain, where the native dehydrogenase would compete. That is a")
print("         limitation of the method, not a result.")

check("  A: SACA with the deletion reaches its expected yield", y_del, 0.6404, tol=2e-3)
check("  A: SACA without the deletion reaches the same yield", y_keep, y_del, tol=1e-3)
check("  A: native dehydrogenase carries zero flux when ACPS is available",
      gcaldd, 0.0, tol=1e-6)
check("  A: ACPS carries the full substrate rate", acps, RATE, tol=1e-3)

rows += [["A", "native, unmodified", round(y_native, 4), ""],
         ["A", "SACA, GCALDD deleted", round(y_del, 4), "as modelled in the report"],
         ["A", "SACA, GCALDD intact", round(y_keep, 4), "construct as described"],
         ["A", "GCALDD flux with both available", round(gcaldd, 4), "native branch unused"],
         ["A", "ACPS flux with both available", round(acps, 4), "carries all substrate"]]

# ---------------------------------------------------------------- Part B
print("\n  B. Where the carbon goes, per route\n")


def co2_traffic(model, sol, top=6):
    met = model.metabolites.get_by_id("co2_c")
    out = []
    for r in met.reactions:
        v = sol.fluxes.get(r.id, 0.0)
        if abs(v) < 1e-6:
            continue
        out.append((r.id, v * r.metabolites[met]))
    return sorted(out, key=lambda kv: -abs(kv[1]))[:top]


decarb = {}
for label, model, sol, y in (("Native glycerate", m_nat, s_native, y_native),
                             ("SACA", m_del, s_del, y_del)):
    poly_c = pha_carbon(model, sol)
    co2_out = sol.fluxes.get(EX_CO2, 0.0)
    o2_in = abs(sol.fluxes.get(EX_O2, 0.0))
    print(f"      {label}")
    print(f"        carbon in {CARBON_IN:.1f}   to polymer {poly_c:.3f}"
          f"   CO2 out {co2_out:.3f}   O2 in {o2_in:.3f}")
    print(f"        closure: polymer + CO2 = "
          f"{(poly_c + co2_out) / CARBON_IN * 100:.1f}% of carbon in")
    for rid, v in co2_traffic(model, sol):
        tag = "  (transport/hydration, not fixation)" if any(
            rid.startswith(p) for p in TRANSPORT_OR_HYDRATION) else ""
        print(f"          {rid:<22s} {v:+9.3f}{tag}")
        decarb[(label, rid)] = v
    rows.append(["B", label, round(y, 4),
                 f"polymer_C={poly_c:.3f}; CO2={co2_out:.3f}; O2={o2_in:.3f}"])
    print()

glxcl = decarb.get(("Native glycerate", "GLXCL"), 0.0)
pdh = decarb.get(("Native glycerate", "PDH"), 0.0)
print(f"      Reviewer A, minor 1, is correct: the native route decarboxylates")
print(f"      twice on the way to acetyl-CoA, not once.")
print(f"        glyoxylate carboligase  releases {glxcl:.3f}")
print(f"        pyruvate dehydrogenase  releases {pdh:.3f}")
print(f"        together                         {glxcl + pdh:.3f}"
      f"  of {CARBON_IN:.1f} carbon in, i.e. "
      f"{(glxcl + pdh) / CARBON_IN * 100:.1f} per cent")
check("  B: the two native decarboxylations account for half the carbon in",
      (glxcl + pdh) / CARBON_IN, 0.5, tol=2e-2)
rows += [["B", "native GLXCL CO2", round(glxcl, 3), "carboligase"],
         ["B", "native PDH CO2", round(pdh, 3), "pyruvate dehydrogenase"]]

# ---------------------------------------------------------------- Part C
print("  C. Why the gain is 25.9 per cent and not 33 or 100\n")

naive_native, naive_saca = 2.0 / 4.0, 1.0
naive_gain = naive_saca / naive_native - 1
obs_gain = y_del / y_native - 1
ceiling = GAMMA_EG / GAMMA_PHA

print(f"      Counting carbon to acetyl-CoA only:")
print(f"        native keeps 2 of 4 = {naive_native:.4f}; SACA keeps 2 of 2 = {naive_saca:.4f}")
print(f"        that predicts a gain of {naive_gain * 100:.0f} per cent,"
      f" not the 33 the reviewer estimated")
print(f"      Counting carbon to polymer, which is what the design is for:")
print(f"        native {y_native:.4f}, SACA {y_del:.4f}, gain {obs_gain * 100:.1f} per cent")
print(f"\n      Electron-balance ceiling = gamma(EG)/gamma(PHA)"
      f" = {GAMMA_EG:.2f}/{GAMMA_PHA:.2f} = {ceiling:.4f}")
print(f"        SACA reaches {y_del / ceiling * 100:.0f} per cent of it,"
      f" native {y_native / ceiling * 100:.0f} per cent")
print("\n      The resolution, and it is visible in Part B: the polymer is more")
print("      reduced per carbon than the substrate (5.40 against 5.00), so the cell")
print("      needs electrons as well as carbon. The native route's oxidative steps")
print("      supply electrons as a by-product of wasting carbon, and it dumps the")
print(f"      surplus on oxygen ({abs(s_native.fluxes.get(EX_O2, 0)):.1f} against"
      f" {abs(s_del.fluxes.get(EX_O2, 0)):.1f} for SACA). SACA wastes no carbon")
print("      assimilating, so it is electron-poor, and has to burn acetyl-CoA")
print("      through the TCA cycle instead: that is the isocitrate dehydrogenase")
print("      and 2-oxoglutarate dehydrogenase flux in Part B. Conserving carbon")
print("      therefore buys less than a carbon count alone predicts.")

check("  C: native polymer yield exceeds the naive 2-of-4 carbon fraction",
      1.0 if y_native > naive_native else 0.0, 1.0)
check("  C: SACA stays below the electron-balance ceiling",
      1.0 if y_del < ceiling else 0.0, 1.0)
check("  C: observed gain matches the reported 25.9 per cent", obs_gain, 0.259, tol=3e-3)

rows += [["C", "naive carbon-to-acetyl-CoA gain", round(naive_gain, 4), "on paper"],
         ["C", "observed polymer gain", round(obs_gain, 4), "from the model"],
         ["C", "electron-balance ceiling", round(ceiling, 4), "gamma ratio"]]

write_csv("12_carbon_electron_balance.csv", ["part", "case", "value", "note"], rows)
sys.exit(finish("12"))
